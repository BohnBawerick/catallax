//! AP242 manufacturing information in a STEP file.
//!
//! Use [`read_step_pmi`] to get a [`StepPmi`] report and [`patch_step_pmi`]
//! to apply source-record edits.

mod patch;

use std::collections::{BTreeMap, BTreeSet};

use catallax_numbers::{Ball, Decider, Rational, Real, Refusal, StrictSign};
use catallax_shapes::distance::{PlanarBoundary, PlanarEdge};
use catallax_shapes::{Circle, Plane, Point3, RPoint3, RVector3, Vector3};
use catallax_step::pmi::{
    Anchor, At, BEVEL_ANGLE, CHAMFER, COMPOSITE, COMPOSITE_STANDARD, COUNTERBORE, COUNTERSINK,
    Camera, ChamferNominal, Characteristic, Crossing, Datum, DatumRef, DatumTarget, EDGE_BREAK,
    FIRST_SIDE, Feature, GeometricTolerance, HEAD_DEPTH, HEAD_DIAMETER, HOLE_DEPTH, HOLE_PILOT,
    HoleHead, HoleSize, INCLUDED_ANGLE, Item, ItemError, ItemKind, KNURL, Limits, Location,
    MAX_SETBACK, MIN_SETBACK, MaterialCondition, ORIENTATION, PartNotes, PartValidator,
    PlaneMeeting, Pmi, PositionControl, PositionFrame, PositionSegment, Process, ProjectedZone,
    SECOND_SIDE, SEMANTIC_TEXT, SavedView, Side, Size, SizeKind, SurfaceTexture, TARGET_DIAMETER,
    TARGET_LENGTH, TARGET_WIDTH, THREAD, THREAD_DEPTH, THROUGH, TargetArea, TargetKind, WIDTH,
    ZoneSpan, off_face,
};

use crate::ImportRefusal;
use crate::assembly::RepresentationLinks;
use crate::geometry_source::ParsedStep;
use crate::part21::{Entity, Graph, Param, parse};
use crate::recognize::{
    Vec3, leaves, length_measure, placement_reference, si_length_scales, si_millimetres,
    unit_millimetres,
};

/// The manufacturing information of a STEP file.
#[derive(Clone, PartialEq, Eq, Debug, Default)]
pub struct StepPmi {
    /// What was read, with faces named by their entity, such as `#17`.
    pub pmi: Pmi<String>,
    /// Diagnostics for unsupported or malformed items and presentation.
    pub skipped: Vec<SkippedPmi>,
    /// Graphics without a semantic item and graphics whose associations include
    /// an unread semantic item.
    pub graphics: Vec<GraphicCallout>,
    /// The entity each item was read from, such as `#412`, by item name: a
    /// tolerance, dimension, datum, target or property. A source patch starts
    /// from it.
    pub sources: BTreeMap<String, String>,
}

/// A graphic callout with no semantic item or with an unread association.
#[derive(Clone, PartialEq, Eq, Debug)]
pub struct GraphicCallout {
    /// The callout entity, such as `#412`.
    pub entity: String,
    /// The callout's name.
    pub name: String,
    /// The presented PMI type its geometry is named with, such as
    /// `position` (recommended practices, table 18), or empty.
    pub kind: String,
    /// The text it shows, from its equivalent Unicode string, if stated.
    pub text: Option<String>,
    /// The faces of the shape aspect it is associated with, if any.
    pub faces: Option<Feature<String>>,
    /// The semantic entities it presents that were not read.
    pub presents: Vec<String>,
    /// Polyline strokes in part coordinates, in millimetres.
    pub polylines_mm: Vec<Vec<[Rational; 3]>>,
    /// Annotation planes that contain the callout.
    pub planes: Vec<GraphicPlane>,
    /// The saved views that show it.
    pub views: Vec<String>,
}

#[derive(PartialEq, Eq, PartialOrd, Ord)]
struct GraphicMetadata {
    text: Option<String>,
    faces: Option<Feature<String>>,
    presents: Vec<String>,
    planes: Vec<GraphicPlane>,
}

/// An annotation plane in part coordinates.
#[derive(Clone, PartialEq, Eq, PartialOrd, Ord, Debug)]
pub struct GraphicPlane {
    /// The plane's origin in millimetres.
    pub origin_mm: [Rational; 3],
    /// Its normal.
    pub normal: [Rational; 3],
    /// Its reference direction.
    pub reference: [Rational; 3],
}

/// An item of manufacturing information that was not read.
#[derive(Clone, PartialEq, Eq, Debug)]
pub struct SkippedPmi {
    /// The entity, such as `#412`.
    pub entity: String,
    /// Its STEP type.
    pub kind: String,
    /// Why it was left out.
    pub reason: String,
}

const ASPECT_PARTS: [&str; 9] = [
    "SHAPE_ASPECT",
    "DATUM_FEATURE",
    "COMPOSITE_GROUP_SHAPE_ASPECT",
    "COMPOSITE_SHAPE_ASPECT",
    "COMPOSITE_UNIT_SHAPE_ASPECT",
    "ALL_AROUND_SHAPE_ASPECT",
    "CENTRE_OF_SYMMETRY",
    "DERIVED_SHAPE_ASPECT",
    "CONTINUOUS_SHAPE_ASPECT",
];

/// The read finishes of each owning shape by name, each with its aspect.
type Finishes<'b> = BTreeMap<u64, BTreeMap<String, Vec<(u64, &'b Item<String>)>>>;

/// Dimension and datum entities this reader knows of and does not read.
const UNREAD: [(&str, &str); 7] = [
    ("ANGULAR_SIZE", "an angular size is not read"),
    (
        "DIMENSIONAL_LOCATION_WITH_PATH",
        "a distance along a path is not read",
    ),
    (
        "DIMENSIONAL_SIZE_WITH_PATH",
        "a size along a path is not read",
    ),
    (
        "DIMENSIONAL_LOCATION_WITH_DATUM_FEATURE",
        "a distance that is also a datum feature is not read",
    ),
    (
        "DIMENSIONAL_SIZE_WITH_DATUM_FEATURE",
        "a size that is also a datum feature is not read",
    ),
    (
        "DATUM_TARGET",
        "a datum target with explicit geometry is not read",
    ),
    ("COMMON_DATUM", "a common datum is not read"),
];

fn reference(param: Option<&Param>) -> Option<u64> {
    match param {
        Some(Param::Ref(id)) => Some(*id),
        _ => None,
    }
}

fn references(param: Option<&Param>) -> Vec<u64> {
    match param {
        Some(Param::Ref(id)) => vec![*id],
        Some(param) => (param.inner().unwrap_or_default().iter())
            .flat_map(|p| references(Some(p)))
            .collect(),
        None => Vec::new(),
    }
}

fn reference_list(param: Option<&Param>) -> Option<Vec<u64>> {
    let refs = reference_sequence(param)?;
    (!refs.is_empty() && refs.iter().collect::<BTreeSet<_>>().len() == refs.len()).then_some(refs)
}

fn reference_sequence(param: Option<&Param>) -> Option<Vec<u64>> {
    let Some(Param::List(items)) = param else {
        return None;
    };
    items.iter().map(|item| reference(Some(item))).collect()
}

fn boolean(param: &Param) -> Option<bool> {
    match param {
        Param::Enum(value) if value == "T" => Some(true),
        Param::Enum(value) if value == "F" => Some(false),
        _ => None,
    }
}

struct TrimEdge {
    id: u64,
    vertices: [u64; 2],
    curve: u64,
    forward: bool,
    same_sense: bool,
}

fn collect_references(params: &[Param], out: &mut Vec<u64>) {
    for param in params {
        match param {
            Param::Ref(id) => out.push(*id),
            value => {
                if let Some(items) = value.inner() {
                    collect_references(items, out);
                }
            }
        }
    }
}

const ISO_8859_SUPPLEMENTS: [[u16; 95]; 8] = [
    [
        0x00A0, 0x0104, 0x02D8, 0x0141, 0x00A4, 0x013D, 0x015A, 0x00A7, 0x00A8, 0x0160, 0x015E,
        0x0164, 0x0179, 0x00AD, 0x017D, 0x017B, 0x00B0, 0x0105, 0x02DB, 0x0142, 0x00B4, 0x013E,
        0x015B, 0x02C7, 0x00B8, 0x0161, 0x015F, 0x0165, 0x017A, 0x02DD, 0x017E, 0x017C, 0x0154,
        0x00C1, 0x00C2, 0x0102, 0x00C4, 0x0139, 0x0106, 0x00C7, 0x010C, 0x00C9, 0x0118, 0x00CB,
        0x011A, 0x00CD, 0x00CE, 0x010E, 0x0110, 0x0143, 0x0147, 0x00D3, 0x00D4, 0x0150, 0x00D6,
        0x00D7, 0x0158, 0x016E, 0x00DA, 0x0170, 0x00DC, 0x00DD, 0x0162, 0x00DF, 0x0155, 0x00E1,
        0x00E2, 0x0103, 0x00E4, 0x013A, 0x0107, 0x00E7, 0x010D, 0x00E9, 0x0119, 0x00EB, 0x011B,
        0x00ED, 0x00EE, 0x010F, 0x0111, 0x0144, 0x0148, 0x00F3, 0x00F4, 0x0151, 0x00F6, 0x00F7,
        0x0159, 0x016F, 0x00FA, 0x0171, 0x00FC, 0x00FD, 0x0163,
    ],
    [
        0x00A0, 0x0126, 0x02D8, 0x00A3, 0x00A4, 0, 0x0124, 0x00A7, 0x00A8, 0x0130, 0x015E, 0x011E,
        0x0134, 0x00AD, 0, 0x017B, 0x00B0, 0x0127, 0x00B2, 0x00B3, 0x00B4, 0x00B5, 0x0125, 0x00B7,
        0x00B8, 0x0131, 0x015F, 0x011F, 0x0135, 0x00BD, 0, 0x017C, 0x00C0, 0x00C1, 0x00C2, 0,
        0x00C4, 0x010A, 0x0108, 0x00C7, 0x00C8, 0x00C9, 0x00CA, 0x00CB, 0x00CC, 0x00CD, 0x00CE,
        0x00CF, 0, 0x00D1, 0x00D2, 0x00D3, 0x00D4, 0x0120, 0x00D6, 0x00D7, 0x011C, 0x00D9, 0x00DA,
        0x00DB, 0x00DC, 0x016C, 0x015C, 0x00DF, 0x00E0, 0x00E1, 0x00E2, 0, 0x00E4, 0x010B, 0x0109,
        0x00E7, 0x00E8, 0x00E9, 0x00EA, 0x00EB, 0x00EC, 0x00ED, 0x00EE, 0x00EF, 0, 0x00F1, 0x00F2,
        0x00F3, 0x00F4, 0x0121, 0x00F6, 0x00F7, 0x011D, 0x00F9, 0x00FA, 0x00FB, 0x00FC, 0x016D,
        0x015D,
    ],
    [
        0x00A0, 0x0104, 0x0138, 0x0156, 0x00A4, 0x0128, 0x013B, 0x00A7, 0x00A8, 0x0160, 0x0112,
        0x0122, 0x0166, 0x00AD, 0x017D, 0x00AF, 0x00B0, 0x0105, 0x02DB, 0x0157, 0x00B4, 0x0129,
        0x013C, 0x02C7, 0x00B8, 0x0161, 0x0113, 0x0123, 0x0167, 0x014A, 0x017E, 0x014B, 0x0100,
        0x00C1, 0x00C2, 0x00C3, 0x00C4, 0x00C5, 0x00C6, 0x012E, 0x010C, 0x00C9, 0x0118, 0x00CB,
        0x0116, 0x00CD, 0x00CE, 0x012A, 0x0110, 0x0145, 0x014C, 0x0136, 0x00D4, 0x00D5, 0x00D6,
        0x00D7, 0x00D8, 0x0172, 0x00DA, 0x00DB, 0x00DC, 0x0168, 0x016A, 0x00DF, 0x0101, 0x00E1,
        0x00E2, 0x00E3, 0x00E4, 0x00E5, 0x00E6, 0x012F, 0x010D, 0x00E9, 0x0119, 0x00EB, 0x0117,
        0x00ED, 0x00EE, 0x012B, 0x0111, 0x0146, 0x014D, 0x0137, 0x00F4, 0x00F5, 0x00F6, 0x00F7,
        0x00F8, 0x0173, 0x00FA, 0x00FB, 0x00FC, 0x0169, 0x016B,
    ],
    [
        0x00A0, 0x0401, 0x0402, 0x0403, 0x0404, 0x0405, 0x0406, 0x0407, 0x0408, 0x0409, 0x040A,
        0x040B, 0x040C, 0x00AD, 0x040E, 0x040F, 0x0410, 0x0411, 0x0412, 0x0413, 0x0414, 0x0415,
        0x0416, 0x0417, 0x0418, 0x0419, 0x041A, 0x041B, 0x041C, 0x041D, 0x041E, 0x041F, 0x0420,
        0x0421, 0x0422, 0x0423, 0x0424, 0x0425, 0x0426, 0x0427, 0x0428, 0x0429, 0x042A, 0x042B,
        0x042C, 0x042D, 0x042E, 0x042F, 0x0430, 0x0431, 0x0432, 0x0433, 0x0434, 0x0435, 0x0436,
        0x0437, 0x0438, 0x0439, 0x043A, 0x043B, 0x043C, 0x043D, 0x043E, 0x043F, 0x0440, 0x0441,
        0x0442, 0x0443, 0x0444, 0x0445, 0x0446, 0x0447, 0x0448, 0x0449, 0x044A, 0x044B, 0x044C,
        0x044D, 0x044E, 0x044F, 0x2116, 0x0451, 0x0452, 0x0453, 0x0454, 0x0455, 0x0456, 0x0457,
        0x0458, 0x0459, 0x045A, 0x045B, 0x045C, 0x00A7, 0x045E,
    ],
    [
        0x00A0, 0, 0, 0, 0x00A4, 0, 0, 0, 0, 0, 0, 0, 0x060C, 0x00AD, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
        0, 0, 0, 0x061B, 0, 0, 0, 0x061F, 0, 0x0621, 0x0622, 0x0623, 0x0624, 0x0625, 0x0626,
        0x0627, 0x0628, 0x0629, 0x062A, 0x062B, 0x062C, 0x062D, 0x062E, 0x062F, 0x0630, 0x0631,
        0x0632, 0x0633, 0x0634, 0x0635, 0x0636, 0x0637, 0x0638, 0x0639, 0x063A, 0, 0, 0, 0, 0,
        0x0640, 0x0641, 0x0642, 0x0643, 0x0644, 0x0645, 0x0646, 0x0647, 0x0648, 0x0649, 0x064A,
        0x064B, 0x064C, 0x064D, 0x064E, 0x064F, 0x0650, 0x0651, 0x0652, 0, 0, 0, 0, 0, 0, 0, 0, 0,
        0, 0, 0,
    ],
    [
        0x00A0, 0x2018, 0x2019, 0x00A3, 0x20AC, 0x20AF, 0x00A6, 0x00A7, 0x00A8, 0x00A9, 0x037A,
        0x00AB, 0x00AC, 0x00AD, 0, 0x2015, 0x00B0, 0x00B1, 0x00B2, 0x00B3, 0x0384, 0x0385, 0x0386,
        0x00B7, 0x0388, 0x0389, 0x038A, 0x00BB, 0x038C, 0x00BD, 0x038E, 0x038F, 0x0390, 0x0391,
        0x0392, 0x0393, 0x0394, 0x0395, 0x0396, 0x0397, 0x0398, 0x0399, 0x039A, 0x039B, 0x039C,
        0x039D, 0x039E, 0x039F, 0x03A0, 0x03A1, 0, 0x03A3, 0x03A4, 0x03A5, 0x03A6, 0x03A7, 0x03A8,
        0x03A9, 0x03AA, 0x03AB, 0x03AC, 0x03AD, 0x03AE, 0x03AF, 0x03B0, 0x03B1, 0x03B2, 0x03B3,
        0x03B4, 0x03B5, 0x03B6, 0x03B7, 0x03B8, 0x03B9, 0x03BA, 0x03BB, 0x03BC, 0x03BD, 0x03BE,
        0x03BF, 0x03C0, 0x03C1, 0x03C2, 0x03C3, 0x03C4, 0x03C5, 0x03C6, 0x03C7, 0x03C8, 0x03C9,
        0x03CA, 0x03CB, 0x03CC, 0x03CD, 0x03CE,
    ],
    [
        0x00A0, 0, 0x00A2, 0x00A3, 0x00A4, 0x00A5, 0x00A6, 0x00A7, 0x00A8, 0x00A9, 0x00D7, 0x00AB,
        0x00AC, 0x00AD, 0x00AE, 0x00AF, 0x00B0, 0x00B1, 0x00B2, 0x00B3, 0x00B4, 0x00B5, 0x00B6,
        0x00B7, 0x00B8, 0x00B9, 0x00F7, 0x00BB, 0x00BC, 0x00BD, 0x00BE, 0, 0, 0, 0, 0, 0, 0, 0, 0,
        0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0x2017, 0x05D0,
        0x05D1, 0x05D2, 0x05D3, 0x05D4, 0x05D5, 0x05D6, 0x05D7, 0x05D8, 0x05D9, 0x05DA, 0x05DB,
        0x05DC, 0x05DD, 0x05DE, 0x05DF, 0x05E0, 0x05E1, 0x05E2, 0x05E3, 0x05E4, 0x05E5, 0x05E6,
        0x05E7, 0x05E8, 0x05E9, 0x05EA, 0, 0, 0x200E, 0x200F,
    ],
    [
        0x00A0, 0x00A1, 0x00A2, 0x00A3, 0x00A4, 0x00A5, 0x00A6, 0x00A7, 0x00A8, 0x00A9, 0x00AA,
        0x00AB, 0x00AC, 0x00AD, 0x00AE, 0x00AF, 0x00B0, 0x00B1, 0x00B2, 0x00B3, 0x00B4, 0x00B5,
        0x00B6, 0x00B7, 0x00B8, 0x00B9, 0x00BA, 0x00BB, 0x00BC, 0x00BD, 0x00BE, 0x00BF, 0x00C0,
        0x00C1, 0x00C2, 0x00C3, 0x00C4, 0x00C5, 0x00C6, 0x00C7, 0x00C8, 0x00C9, 0x00CA, 0x00CB,
        0x00CC, 0x00CD, 0x00CE, 0x00CF, 0x011E, 0x00D1, 0x00D2, 0x00D3, 0x00D4, 0x00D5, 0x00D6,
        0x00D7, 0x00D8, 0x00D9, 0x00DA, 0x00DB, 0x00DC, 0x0130, 0x015E, 0x00DF, 0x00E0, 0x00E1,
        0x00E2, 0x00E3, 0x00E4, 0x00E5, 0x00E6, 0x00E7, 0x00E8, 0x00E9, 0x00EA, 0x00EB, 0x00EC,
        0x00ED, 0x00EE, 0x00EF, 0x011F, 0x00F1, 0x00F2, 0x00F3, 0x00F4, 0x00F5, 0x00F6, 0x00F7,
        0x00F8, 0x00F9, 0x00FA, 0x00FB, 0x00FC, 0x0131, 0x015F,
    ],
];

/// A STEP string with its control directives decoded.
fn decode(raw: &str) -> Option<String> {
    let mut out = String::new();
    let mut rest = raw;
    let mut page = b'A';
    while let Some(at) = rest.find('\\') {
        out.push_str(&rest[..at]);
        let tail = &rest[at..];
        if let Some(body) = tail.strip_prefix("\\\\") {
            out.push('\\');
            rest = body;
        } else if let [b'\\', b'P', letter @ b'A'..=b'I', b'\\', ..] = tail.as_bytes() {
            page = *letter;
            rest = &tail[4..];
        } else if let Some(body) = tail.strip_prefix("\\S\\") {
            let character = *body.as_bytes().first()?;
            if !(b' '..=b'~').contains(&character) {
                return None;
            }
            let code = if page == b'A' {
                u16::from(character) + 128
            } else {
                ISO_8859_SUPPLEMENTS[usize::from(page - b'B')][usize::from(character - b' ')]
            };
            if code == 0 {
                return None;
            }
            out.push(char::from_u32(u32::from(code))?);
            rest = &body[1..];
        } else if let Some(body) = tail.strip_prefix("\\X\\") {
            let code = u32::from_str_radix(body.get(..2)?, 16).ok()?;
            out.push(char::from_u32(code)?);
            rest = &body[2..];
        } else {
            let (width, body) = if let Some(body) = tail.strip_prefix("\\X2\\") {
                (4, body)
            } else {
                (8, tail.strip_prefix("\\X4\\")?)
            };
            let (encoded, after) = body.split_once("\\X0\\")?;
            if encoded.is_empty() || encoded.len() % width != 0 {
                return None;
            }
            let codes = encoded
                .as_bytes()
                .chunks_exact(width)
                .map(|chunk| u32::from_str_radix(std::str::from_utf8(chunk).ok()?, 16).ok());
            if width == 4 {
                let units = codes
                    .map(|code| code.map(|code| code as u16))
                    .collect::<Option<Vec<_>>>()?;
                for character in char::decode_utf16(units) {
                    out.push(character.ok()?);
                }
            } else {
                for code in codes {
                    out.push(char::from_u32(code?)?);
                }
            }
            rest = after;
        }
    }
    out.push_str(rest);
    Some(out)
}

pub(crate) fn assembly_name(param: Option<&Param>) -> Option<String> {
    if let Some(Param::Str(raw)) = param {
        Some(decode(raw).unwrap_or_else(|| raw.to_string()))
    } else {
        None
    }
}

fn string(param: Option<&Param>) -> Option<String> {
    match param {
        Some(Param::Str(text)) => decode(text),
        _ => None,
    }
}

fn number(param: Option<&Param>) -> Option<Rational> {
    match param? {
        Param::Number(number) => number.rational(),
        Param::Typed(typed) => number(typed.1.first()),
        _ => None,
    }
}

fn coordinates(param: Option<&Param>) -> Option<[Rational; 3]> {
    let Some(Param::List(values)) = param else {
        return None;
    };
    let [x, y, z] = values.as_slice() else {
        return None;
    };
    Some([number(Some(x))?, number(Some(y))?, number(Some(z))?])
}

/// A datum reference compartment's modifier: its material boundary, or none.
fn datum_boundary(param: &Param) -> Result<Option<MaterialCondition>, String> {
    let items = match param {
        Param::Unset => return Ok(None),
        Param::List(items) if !items.is_empty() => items,
        _ => return Err("a datum reference has an unreadable modifier".into()),
    };
    let mut found = None;
    for item in items {
        let name = match item {
            Param::Typed(typed) if typed.0 == "SIMPLE_DATUM_REFERENCE_MODIFIER" => {
                match typed.1.as_slice() {
                    [Param::Enum(name)] => name.as_str(),
                    _ => return Err("a datum reference has an unreadable modifier".into()),
                }
            }
            Param::Typed(typed) => return Err(format!("a datum reference has a {}", typed.0)),
            _ => return Err("a datum reference has an unreadable modifier".into()),
        };
        let material = match name {
            "MAXIMUM_MATERIAL_REQUIREMENT" => MaterialCondition::Maximum,
            "LEAST_MATERIAL_REQUIREMENT" => MaterialCondition::Least,
            other => return Err(format!("a datum reference has the modifier {other}")),
        };
        if found.replace(material).is_some() {
            return Err("a datum reference has more than one modifier".into());
        }
    }
    Ok(found)
}

fn sub3(a: &[Rational; 3], b: &[Rational; 3]) -> [Rational; 3] {
    [&a[0] - &b[0], &a[1] - &b[1], &a[2] - &b[2]]
}

fn neg3(a: &[Rational; 3]) -> [Rational; 3] {
    sub3(&[Rational::zero(), Rational::zero(), Rational::zero()], a)
}

fn dot3(a: &[Rational; 3], b: &[Rational; 3]) -> Rational {
    &(&(&a[0] * &b[0]) + &(&a[1] * &b[1])) + &(&a[2] * &b[2])
}

fn cross3(a: &[Rational; 3], b: &[Rational; 3]) -> [Rational; 3] {
    [
        &(&a[1] * &b[2]) - &(&a[2] * &b[1]),
        &(&a[2] * &b[0]) - &(&a[0] * &b[2]),
        &(&a[0] * &b[1]) - &(&a[1] * &b[0]),
    ]
}

fn is_zero3(a: &[Rational; 3]) -> bool {
    a.iter().all(Rational::is_zero)
}

/// An `AXIS2_PLACEMENT_3D` with its defaults filled in, in file units.
struct Placement {
    name: String,
    origin: [Rational; 3],
    axis: [Rational; 3],
    reference: [Rational; 3],
}

enum ZoneForm {
    Cylinder,
    Circle,
    Other,
}

/// One geometric tolerance entity: a plain tolerance or one segment of a
/// position control.
struct Segment {
    value: Rational,
    zone_form: ZoneForm,
    material: Option<MaterialCondition>,
    datums: Vec<(DatumRef, u64)>,
    target: u64,
    projected: Option<(Rational, u64)>,
    name: Option<String>,
}

struct RoundSurface {
    placement: u64,
    axis: Placement,
    radius: Rational,
    angle: Option<Rational>,
}

struct Reader<'a> {
    g: &'a Graph,
    /// Every entity that refers to an entity, by the entity referred to.
    sharing: BTreeMap<u64, Vec<u64>>,
    representation_links: RepresentationLinks,
    orphaned_targets: std::cell::OnceCell<BTreeMap<u64, Vec<(u64, bool)>>>,
    draughting_membership: BTreeMap<u64, Vec<u64>>,
    plane_membership: BTreeMap<u64, Vec<(u64, bool)>>,
    /// The faces each shape representation holds, as they are asked for.
    representation_faces: std::cell::RefCell<BTreeMap<u64, std::rc::Rc<BTreeSet<u64>>>>,
}

struct FaceUsage {
    owner: u64,
    faces: Feature<String>,
    representations: BTreeSet<u64>,
}

/// One item as read, before names are made unique.
struct Found {
    order: u64,
    datum_sources: Vec<u64>,
    name: Option<String>,
    kind: ItemKind<String>,
}

impl<'a> Reader<'a> {
    fn new(g: &'a Graph) -> Self {
        let mut sharing: BTreeMap<u64, Vec<u64>> = BTreeMap::new();
        let mut draughting_membership = BTreeMap::<u64, Vec<u64>>::new();
        let mut plane_membership = BTreeMap::<u64, Vec<(u64, bool)>>::new();
        let mut found = Vec::new();
        for (id, entity) in g {
            found.clear();
            for (_, params) in &entity.parts {
                collect_references(params, &mut found);
            }
            found.sort_unstable();
            found.dedup();
            for target in &found {
                sharing.entry(*target).or_default().push(*id);
            }
            if let Some(members) =
                Self::draughting_model(entity).and_then(|fields| reference_list(fields.get(1)))
            {
                for member in members {
                    draughting_membership.entry(member).or_default().push(*id);
                }
            }
            if let Some(plane) = entity.part("ANNOTATION_PLANE") {
                let parsed = reference_list(plane.get(3));
                let valid = parsed.is_some();
                let members = parsed.unwrap_or_else(|| references(plane.get(3)));
                for member in members {
                    plane_membership
                        .entry(member)
                        .or_default()
                        .push((*id, valid));
                }
            }
        }
        Self {
            g,
            sharing,
            representation_links: RepresentationLinks::read(g).0,
            orphaned_targets: Default::default(),
            draughting_membership,
            plane_membership,
            representation_faces: Default::default(),
        }
    }

    /// The faces a shape representation holds through its solids, shells
    /// and face sets. A mapped item or another representation is not
    /// followed, so a face of another part is never among them.
    fn faces_in(&self, representation: u64) -> std::rc::Rc<BTreeSet<u64>> {
        if let Some(faces) = self.representation_faces.borrow().get(&representation) {
            return faces.clone();
        }
        let mut faces = BTreeSet::new();
        let mut pending: Vec<u64> = self
            .entity(representation)
            .and_then(|entity| {
                entity
                    .parts
                    .iter()
                    .find_map(|(_, params)| reference_list(params.get(1)))
            })
            .unwrap_or_default();
        let mut seen = BTreeSet::new();
        while let Some(id) = pending.pop() {
            if !seen.insert(id) {
                continue;
            }
            let Some(entity) = self.entity(id) else {
                continue;
            };
            match entity.type_name() {
                "ADVANCED_FACE" | "FACE_SURFACE" => {
                    faces.insert(id);
                }
                "MANIFOLD_SOLID_BREP"
                | "BREP_WITH_VOIDS"
                | "FACETED_BREP"
                | "CLOSED_SHELL"
                | "OPEN_SHELL"
                | "ORIENTED_CLOSED_SHELL"
                | "ORIENTED_OPEN_SHELL"
                | "CONNECTED_FACE_SET"
                | "SHELL_BASED_SURFACE_MODEL" => {
                    for (_, params) in &entity.parts {
                        collect_references(params, &mut pending);
                    }
                }
                _ => {}
            }
        }
        let faces = std::rc::Rc::new(faces);
        self.representation_faces
            .borrow_mut()
            .insert(representation, faces.clone());
        faces
    }

    /// Shape representations named by the part or reached through a plain
    /// representation relationship, and those of the parts it places: what a
    /// product that places others says is on their faces.
    fn part_representations(&self, owner: u64) -> BTreeSet<u64> {
        let mut representations = BTreeSet::new();
        let mut pending = vec![owner];
        let mut seen = BTreeSet::new();
        while let Some(shape) = pending.pop() {
            if !seen.insert(shape) {
                continue;
            }
            representations.extend(
                self.sharing_at(shape, "SHAPE_DEFINITION_REPRESENTATION", 0)
                    .into_iter()
                    .filter_map(|(_, params)| {
                        (reference(params.first()) == Some(shape))
                            .then(|| reference(params.get(1)))
                            .flatten()
                    })
                    .flat_map(|root| self.representation_links.related(root)),
            );
            let definition = self
                .entity(shape)
                .and_then(|entity| entity.part("PRODUCT_DEFINITION_SHAPE"))
                .and_then(|params| reference(params.get(2)));
            let usages = definition.map_or_else(Vec::new, |definition| {
                self.sharing_at(definition, "NEXT_ASSEMBLY_USAGE_OCCURRENCE", 3)
            });
            for (_, params) in usages {
                if reference(params.get(3)) == definition
                    && let Some(child) = reference(params.get(4))
                {
                    pending.extend(self.shapes_of(child));
                }
            }
        }
        representations
    }

    /// The shapes of a product definition.
    fn shapes_of(&self, definition: u64) -> Vec<u64> {
        self.sharing_at(definition, "PRODUCT_DEFINITION_SHAPE", 2)
            .into_iter()
            .map(|(shape, _)| shape)
            .collect()
    }

    fn entity(&self, id: u64) -> Option<&'a Entity> {
        self.g.get(&id)
    }

    fn owner_shapes(&self, id: u64) -> BTreeSet<u64> {
        let mut pending = vec![id];
        // A surface texture representation is owned through its property.
        pending.extend(
            self.sharing_at(id, "PROPERTY_DEFINITION_REPRESENTATION", 1)
                .into_iter()
                .filter_map(|(_, params)| reference(params.first())),
        );
        let mut seen = BTreeSet::new();
        let mut shapes = BTreeSet::new();
        while let Some(id) = pending.pop() {
            let Some(entity) = self.entity(id).filter(|_| seen.insert(id)) else {
                continue;
            };
            if entity.type_name() == "PRODUCT_DEFINITION_SHAPE" {
                shapes.insert(id);
                continue;
            }
            // Ownership is through the aspect or property, never geometry.
            if matches!(entity.type_name(), "PRODUCT_DEFINITION" | "ADVANCED_FACE")
                || entity.type_name().ends_with("SHAPE_REPRESENTATION")
            {
                continue;
            }
            for (_, params) in &entity.parts {
                collect_references(params, &mut pending);
            }
        }
        shapes
    }

    fn candidate_owners(&self, item: &Candidate<'_>) -> BTreeSet<u64> {
        if matches!(item.kind, PmiKind::Target)
            && let Ok(usage) = self.target_face_usage(item.id, None)
        {
            return BTreeSet::from([usage.owner]);
        }
        self.owner_shapes(item.id)
    }

    fn has(&self, id: u64, part: &str) -> bool {
        self.entity(id).is_some_and(|e| e.part(part).is_some())
    }

    /// The entities of type `kind` that refer to `id` in parameter `index`.
    fn sharing_at(&self, id: u64, kind: &str, index: usize) -> Vec<(u64, &'a [Param])> {
        let mut out = Vec::new();
        for user in self.sharing.get(&id).map_or(&[][..], Vec::as_slice) {
            if let Some(entity) = self.entity(*user)
                && let Some(params) = entity.part(kind)
                && references(params.get(index)).contains(&id)
            {
                out.push((*user, params));
            }
        }
        out
    }

    /// Name, description, relating and related aspect of a relationship,
    /// whichever subtype or complex form it is written in.
    fn relationship(&self, id: u64) -> Option<(String, u64, u64)> {
        let entity = self.entity(id)?;
        let params = match entity.part("SHAPE_ASPECT_RELATIONSHIP") {
            Some(params) if params.len() >= 4 => params,
            _ if entity.parts.len() == 1 => entity.parts[0].1.as_slice(),
            _ => return None,
        };
        Some((
            string(params.first()).unwrap_or_default(),
            reference(params.get(2))?,
            reference(params.get(3))?,
        ))
    }

    /// The parameters every shape aspect has: name, description, shape, flag.
    fn aspect_params(&self, id: u64) -> Option<&'a [Param]> {
        let entity = self.entity(id)?;
        if let Some(params) = entity.part("SHAPE_ASPECT").filter(|p| p.len() >= 4) {
            return Some(params);
        }
        (entity.parts.len() == 1 && ASPECT_PARTS.contains(&entity.type_name()))
            .then(|| entity.parts[0].1.as_slice())
    }

    fn id_attribute(&self, id: u64) -> Option<String> {
        self.sharing_at(id, "ID_ATTRIBUTE", 1)
            .first()
            .and_then(|(_, params)| string(params.first()))
            .filter(|name| !name.is_empty())
    }

    /// The faces a usage ties straight to an aspect, if it has one.
    fn used_faces(&self, aspect: u64) -> Result<Option<Feature<String>>, String> {
        Ok(self.face_usage(aspect)?.map(|usage| usage.faces))
    }

    fn face_usage(&self, aspect: u64) -> Result<Option<FaceUsage>, String> {
        let owner = self
            .aspect_params(aspect)
            .and_then(|fields| reference(fields.get(2)))
            .filter(|id| self.has(*id, "PRODUCT_DEFINITION_SHAPE"));
        let mut faces = Vec::new();
        let mut representations = BTreeSet::new();
        let mut part_representations = None;
        for kind in [
            "GEOMETRIC_ITEM_SPECIFIC_USAGE",
            "ITEM_IDENTIFIED_REPRESENTATION_USAGE",
        ] {
            for (usage, params) in self.sharing_at(aspect, kind, 2) {
                let [
                    Param::Str(_),
                    Param::Str(_) | Param::Unset,
                    definition,
                    Param::Ref(representation),
                    identified,
                ] = params
                else {
                    return Err(format!("its face usage #{usage} has invalid attributes"));
                };
                let Some(owner) = owner else {
                    return Err(format!(
                        "its face usage #{usage} names no part representation"
                    ));
                };
                if reference(Some(definition)) != Some(aspect) {
                    return Err(format!("its face usage #{usage} must name one feature"));
                }
                if !part_representations
                    .get_or_insert_with(|| self.part_representations(owner))
                    .contains(representation)
                {
                    return Err(format!(
                        "its face usage #{usage} names representation #{representation}, which is not of the aspect's part"
                    ));
                }
                let items = match identified {
                    Param::Ref(id) => Some(vec![*id]),
                    Param::Typed(typed)
                        if kind == "ITEM_IDENTIFIED_REPRESENTATION_USAGE"
                            && typed.0 == "SET_REPRESENTATION_ITEM"
                            && typed.1.len() == 1 =>
                    {
                        reference_list(typed.1.first())
                    }
                    _ => None,
                }
                .ok_or_else(|| {
                    format!("its face usage #{usage} has an invalid identified face select")
                })?;
                // A plain relationship says two representations are one shape, and
                // some files name the face through the one that does not list it.
                let held: BTreeSet<u64> = self
                    .representation_links
                    .related(*representation)
                    .flat_map(|related| self.faces_in(related).iter().copied().collect::<Vec<_>>())
                    .collect();
                for item in items {
                    let kind = self.entity(item).map_or("", Entity::type_name);
                    if kind != "ADVANCED_FACE" && kind != "FACE_SURFACE" {
                        return Err(format!("it is attached to {kind}, not to a face"));
                    }
                    if !held.contains(&item) {
                        return Err(format!(
                            "its face usage #{usage} names face #{item}, which representation #{representation} does not hold"
                        ));
                    }
                    let name = format!("#{item}");
                    if !faces.contains(&name) {
                        faces.push(name);
                    }
                }
                representations.insert(*representation);
            }
        }
        Ok(owner.filter(|_| !faces.is_empty()).map(|owner| FaceUsage {
            owner,
            faces,
            representations,
        }))
    }

    fn pattern_member(&self, aspect: u64, relationship: u64) -> Option<u64> {
        let entity = self.entity(relationship)?;
        if entity.type_name() != "SHAPE_ASPECT_RELATIONSHIP" || entity.parts.len() != 1 {
            return None;
        }
        let (_, relating, related) = self.relationship(relationship)?;
        (relating == aspect && !self.has(related, "DATUM")).then_some(related)
    }

    /// The features an aspect stands for: one, or the members of a pattern.
    fn features(&self, aspect: u64, depth: u32) -> Result<Vec<Feature<String>>, String> {
        if depth > 4 {
            return Err("its features are nested too deeply".into());
        }
        if let Some(faces) = self.used_faces(aspect)? {
            return Ok(vec![faces]);
        }
        let members: Vec<_> = self
            .sharing
            .get(&aspect)
            .into_iter()
            .flatten()
            .filter_map(|&user| self.pattern_member(aspect, user))
            .collect();
        if members.is_empty() {
            return Err("it is attached to no face".into());
        }
        let owner = self
            .aspect_params(aspect)
            .and_then(|fields| reference(fields.get(2)));
        let mut features = Vec::new();
        for member in members {
            if self
                .aspect_params(member)
                .and_then(|fields| reference(fields.get(2)))
                != owner
            {
                return Err(format!(
                    "its pattern member #{member} belongs to another part"
                ));
            }
            features.extend(self.features(member, depth + 1)?);
        }
        let params = self.aspect_params(aspect).unwrap_or(&[]);
        let merged = [string(params.first()), string(params.get(1))]
            .into_iter()
            .flatten()
            .any(|text| text == "multiple elements");
        if merged {
            let mut faces: Feature<String> = Vec::new();
            for face in features.into_iter().flatten() {
                if !faces.contains(&face) {
                    faces.push(face);
                }
            }
            return Ok(vec![faces]);
        }
        Ok(features)
    }

    fn one_feature(&self, aspect: u64) -> Result<Feature<String>, String> {
        let mut features = self.features(aspect, 0)?;
        if features.len() != 1 {
            return Err("it applies to a pattern where one feature is expected".into());
        }
        Ok(features.remove(0))
    }

    fn face_surface(&self, face: &str) -> Option<u64> {
        face.strip_prefix('#')
            .and_then(|id| id.parse().ok())
            .and_then(|id| self.entity(id))
            .and_then(|face| reference(face.parts[0].1.get(2)))
    }

    fn round(&self, face: &str) -> bool {
        self.face_surface(face)
            .and_then(|surface| self.entity(surface))
            .is_some_and(|surface| surface.type_name() == "CYLINDRICAL_SURFACE")
    }

    fn read_round(&self, id: u64, cone: bool) -> Option<RoundSurface> {
        let kind = if cone {
            "CONICAL_SURFACE"
        } else {
            "CYLINDRICAL_SURFACE"
        };
        let params = self.entity(id)?.part(kind)?;
        let placement = reference(params.get(1))?;
        let axis = self.placement(placement)?;
        let radius = number(params.get(2))?;
        let angle = if cone {
            Some(number(params.get(3))?)
        } else {
            None
        };
        (cone || radius > Rational::zero()).then_some(RoundSurface {
            placement,
            axis,
            radius,
            angle,
        })
    }

    fn round_feature(&self, faces: &[String], cone: bool) -> Result<RoundSurface, String> {
        let mut surfaces = faces.iter().map(|face| {
            self.face_surface(face)
                .ok_or("a size face has no readable surface")
        });
        let first = surfaces.next().ok_or("the size has no face")??;
        let bad_surface = if cone {
            "the head is not conical"
        } else {
            "a size face is not cylindrical"
        };
        let shape = self.read_round(first, cone).ok_or(bad_surface)?;
        for surface in surfaces {
            let surface = surface?;
            if surface == first {
                continue;
            }
            let other = self.read_round(surface, cone).ok_or(bad_surface)?;
            if shape.radius != other.radius
                || shape.angle != other.angle
                || (if cone {
                    shape.placement != other.placement
                } else {
                    !is_zero3(&cross3(&shape.axis.axis, &other.axis.axis))
                        || !is_zero3(&cross3(
                            &sub3(&other.axis.origin, &shape.axis.origin),
                            &shape.axis.axis,
                        ))
                })
            {
                return Err("the size groups non-equivalent faces".into());
            }
        }
        Ok(shape)
    }

    /// A length in millimetres from a measure in any of its written forms,
    /// with the name it carries as a representation item.
    fn length(&self, id: u64) -> Option<(String, Rational)> {
        let (name, value, unit) = self.length_fields(id)?;
        let scale = unit_millimetres(self.g, reference(Some(unit))?, 0).ok()?;
        let (_, value) = length_measure(value)?;
        Some((name.unwrap_or_default(), &value * &scale))
    }

    fn length_fields(&self, id: u64) -> Option<(Option<String>, &Param, &Param)> {
        let entity = self.entity(id)?;
        if let Some([value, unit]) = entity.part("MEASURE_WITH_UNIT") {
            let name = entity
                .part("REPRESENTATION_ITEM")
                .and_then(|params| string(params.first()));
            return Some((name, value, unit));
        }
        match (entity.type_name(), entity.parts[0].1.as_slice()) {
            ("MEASURE_REPRESENTATION_ITEM", [name, value, unit]) => {
                Some((string(Some(name)), value, unit))
            }
            (
                "LENGTH_MEASURE_WITH_UNIT"
                | "NON_NEGATIVE_LENGTH_MEASURE_WITH_UNIT"
                | "POSITIVE_LENGTH_MEASURE_WITH_UNIT",
                [value, unit],
            ) => Some((None, value, unit)),
            _ => None,
        }
    }

    fn distance_accuracy(&self, owner: u64) -> Rational {
        self.part_representations(owner)
            .into_iter()
            .filter_map(|id| {
                let representation = self.entity(id)?;
                let context = self.entity(reference(representation.parts[0].1.get(2))?)?;
                reference_list(context.part("GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT")?.last())
            })
            .flatten()
            .filter_map(|id| {
                let [value, unit, name, _] =
                    self.entity(id)?.part("UNCERTAINTY_MEASURE_WITH_UNIT")?
                else {
                    return None;
                };
                if string(Some(name)).as_deref() != Some("distance_accuracy_value") {
                    return None;
                }
                let (_, value) = length_measure(value)?;
                let scale = unit_millimetres(self.g, reference(Some(unit))?, 0).ok()?;
                Some(&value * &scale)
            })
            .max()
            .unwrap_or_default()
            .max(Rational::zero())
    }

    fn datum_letter(&self, datum: u64) -> Option<String> {
        let entity = self.entity(datum)?;
        if entity.type_name() != "DATUM" || entity.parts.len() != 1 {
            return None;
        }
        string(entity.parts[0].1.get(4))
    }

    /// A datum is a single datum record. Its name, description and flag only label
    /// it, and files that fill them in, such as NIST's, mean the same datum.
    fn datum_carrier(&self, datum: u64) -> Result<(), String> {
        let fields = self
            .entity(datum)
            .filter(|entity| entity.parts.len() == 1)
            .and_then(|entity| entity.part("DATUM"))
            .ok_or("it is not a single datum")?;
        match fields {
            [Param::Str(_), _, _, Param::Enum(_), _] => Ok(()),
            _ => Err(format!("datum #{datum} has unreadable attributes")),
        }
    }

    /// The product definitional flag of a shape aspect record.
    fn definitional_flag(&self, aspect: u64) -> Option<&'a str> {
        match self.aspect_params(aspect)?.get(3)? {
            Param::Enum(flag) => Some(flag.as_str()),
            _ => None,
        }
    }

    fn datum_features(&self, id: u64) -> Result<Vec<u64>, String> {
        let owner = self
            .entity(id)
            .and_then(|entity| entity.part("DATUM"))
            .and_then(|fields| reference(fields.get(2)))
            .filter(|id| self.has(*id, "PRODUCT_DEFINITION_SHAPE"))
            .ok_or("its datum has no owning part")?;
        let mut features = Vec::new();
        for user in self.sharing.get(&id).map_or(&[][..], Vec::as_slice) {
            let Some((_, relating, related)) = self.relationship(*user) else {
                continue;
            };
            if related != id {
                continue;
            }
            if self.has(relating, "DATUM_TARGET") {
                return Err("it is established by datum targets with explicit geometry".into());
            }
            if !self.has(relating, "DATUM_FEATURE") {
                continue;
            }
            if self
                .aspect_params(relating)
                .and_then(|fields| reference(fields.get(2)))
                != Some(owner)
            {
                return Err(format!(
                    "its datum feature #{relating} belongs to another part"
                ));
            }
            if self.definitional_flag(relating) != Some("T") {
                return Err(format!(
                    "its datum feature #{relating} needs .T. as its product definitional flag"
                ));
            }
            features.push(relating);
        }
        Ok(features)
    }

    fn datum(&self, id: u64) -> Result<Found, String> {
        let letter = self
            .datum_letter(id)
            .ok_or("it has no identification letter")?;
        self.datum_carrier(id)?;
        let features = self.datum_features(id)?;
        let targeted = !self.placed_targets(id)?.is_empty();
        if features.is_empty() && targeted {
            return Err(
                "it is set up only by datum targets, with no datum feature to name its faces"
                    .into(),
            );
        }
        let [relating] = features.as_slice() else {
            return Err("it does not have exactly one datum feature".into());
        };
        let relating = *relating;
        let name = self.id_attribute(relating);
        // A datum feature is one feature however many faces it has. As a
        // group it stands for each member on its own, which only one can.
        let members = self.features(relating, 0)?;
        if self.has(relating, "COMPOSITE_GROUP_SHAPE_ASPECT") && members.len() != 1 {
            return Err("it is on each feature of a pattern".into());
        }
        let mut faces: Feature<String> = Vec::new();
        for face in members.into_iter().flatten() {
            if !faces.contains(&face) {
                faces.push(face);
            }
        }
        Ok(Found {
            order: id,
            datum_sources: Vec::new(),
            name,
            kind: ItemKind::Datum(Datum {
                letter,
                feature: faces,
            }),
        })
    }

    /// The nominal value and limits a dimension states.
    fn dimension_value(&self, id: u64) -> Result<(Option<Rational>, Option<Limits>), String> {
        self.dimension_value_as(id, Self::length)
    }

    fn dimension_value_as(
        &self,
        id: u64,
        measure: fn(&Self, u64) -> Option<(String, Rational)>,
    ) -> Result<(Option<Rational>, Option<Limits>), String> {
        let (mut nominal, mut upper, mut lower) = (None, None, None);
        let mut basic = false;
        for (_, params) in self.sharing_at(id, "DIMENSIONAL_CHARACTERISTIC_REPRESENTATION", 0) {
            let Some(representation) = reference(params.get(1)).and_then(|r| self.entity(r)) else {
                continue;
            };
            for item in references(representation.parts[0].1.get(1)) {
                let Some(entity) = self.entity(item) else {
                    continue;
                };
                if let Some(qualified) = entity.part("QUALIFIED_REPRESENTATION_ITEM") {
                    for qualifier in references(qualified.first()) {
                        if self.has(qualifier, "TYPE_QUALIFIER") {
                            return Err(
                                "its value has a maximum, minimum or average qualifier".into()
                            );
                        }
                    }
                }
                if let Some((name, value)) = measure(self, item) {
                    if name.contains("upper") {
                        upper = Some(value);
                    } else if name.contains("lower") {
                        lower = Some(value);
                    } else {
                        nominal = Some(value);
                    }
                    continue;
                }
                match entity.type_name() {
                    "DESCRIPTIVE_REPRESENTATION_ITEM" => {
                        let params = entity.parts[0].1.as_slice();
                        // A reference dimension, or any other note, changes what the
                        // dimension means, and there is nowhere to keep it.
                        let note = string(params.get(1)).unwrap_or_default();
                        if note == "theoretical" {
                            basic = true;
                            continue;
                        }
                        return Err(match note.as_str() {
                            "auxiliary" => "it is a reference (auxiliary) dimension".into(),
                            _ => format!("it carries the note `{note}`"),
                        });
                    }
                    "COMPOUND_REPRESENTATION_ITEM" => {
                        return Err("it has dimension modifiers".into());
                    }
                    _ => {}
                }
            }
        }
        let mut limits = None;
        for (_, params) in self.sharing_at(id, "PLUS_MINUS_TOLERANCE", 1) {
            let Some(range) = reference(params.first()).and_then(|r| self.entity(r)) else {
                continue;
            };
            let fields = range.parts[0].1.as_slice();
            limits = Some(match range.type_name() {
                "TOLERANCE_VALUE" => {
                    let bound = |index: usize| {
                        reference(fields.get(index))
                            .and_then(|measure| self.length(measure))
                            .map(|(_, value)| value)
                            .ok_or("a deviation is not a length")
                    };
                    let (lower, upper) = (bound(0)?, bound(1)?);
                    // NIST's files list the two bounds of a symmetric tolerance
                    // upper first. Equal and opposite, they mean one thing.
                    let swapped = lower > Rational::zero() && upper == -lower.clone();
                    let (lower, upper) = if swapped {
                        (upper, lower)
                    } else {
                        (lower, upper)
                    };
                    Limits::Deviations { upper, lower }
                }
                "LIMITS_AND_FITS" => {
                    // Written as `H` and `7`, or whole as `H7` in either field.
                    let class = format!(
                        "{}{}",
                        string(fields.first()).unwrap_or_default().trim(),
                        string(fields.get(2)).unwrap_or_default().trim()
                    );
                    let split = class
                        .find(|c: char| c.is_ascii_digit())
                        .unwrap_or(class.len());
                    Limits::Fit {
                        deviation: class[..split].to_owned(),
                        grade: class[split..].to_owned(),
                    }
                }
                other => return Err(format!("its limits are a {other}")),
            });
        }
        if limits.is_none()
            && let (Some(nominal), Some(upper), Some(lower)) = (&nominal, &upper, &lower)
        {
            limits = Some(Limits::Deviations {
                upper: upper - nominal,
                lower: lower - nominal,
            });
        }
        if basic {
            if limits.is_some() {
                return Err("it is basic (theoretical) and has limits".into());
            }
            limits = Some(Limits::Basic);
        }
        Ok((nominal, limits))
    }

    fn hole_attribute(&self, aspect: u64, name: &str) -> Result<Option<u64>, String> {
        let properties = self.sharing_at(aspect, "PROPERTY_DEFINITION", 2);
        let mut matching = properties.into_iter().filter(|(_, params)| {
            matches!(params.first(), Some(Param::Str(value)) if value == name)
                && matches!(params.get(1), Some(Param::Str(value)) if value == "user defined attribute")
        });
        let Some((id, _)) = matching.next() else {
            return Ok(None);
        };
        let links = self.sharing_at(id, "PROPERTY_DEFINITION_REPRESENTATION", 0);
        if matching.next().is_none()
            && let [(_, link)] = links.as_slice()
            && let Some(rep) = reference(link.get(1)).and_then(|id| self.entity(id))
            && let [item] = references(rep.parts[0].1.get(1)).as_slice()
        {
            return Ok(Some(*item));
        }
        Err(format!("the `{name}` attribute has no unique value"))
    }

    fn hole_text(&self, item: u64) -> Option<String> {
        let params = self.entity(item)?.part("DESCRIPTIVE_REPRESENTATION_ITEM")?;
        string(params.get(1))
    }

    fn hole_length(&self, item: u64, name: &str) -> Result<Rational, String> {
        self.length(item)
            .map(|(_, value)| value)
            .ok_or_else(|| format!("the `{name}` attribute is not a length with a known unit"))
    }

    fn degrees(&self, item: u64) -> Option<Rational> {
        let measure = self.entity(item)?;
        measure.part("PLANE_ANGLE_MEASURE_WITH_UNIT")?;
        let params = measure.part("MEASURE_WITH_UNIT")?;
        let unit = self.entity(reference(params.get(1))?)?;
        unit.part("PLANE_ANGLE_UNIT")?;
        let conversion = unit.part("CONVERSION_BASED_UNIT")?;
        if !matches!(conversion.first(), Some(Param::Str(name)) if name.eq_ignore_ascii_case("degree"))
        {
            return None;
        }
        let factor = self
            .entity(reference(conversion.get(1))?)?
            .part("PLANE_ANGLE_MEASURE_WITH_UNIT")?;
        let radian = self.entity(reference(factor.get(1))?)?;
        radian.part("PLANE_ANGLE_UNIT")?;
        let si = radian.part("SI_UNIT")?;
        if !matches!(si, [Param::Unset, Param::Enum(name)] if name == "RADIAN") {
            return None;
        }
        // The factor is pi / 180 to however many digits the writer used.
        let stated = number(factor.first())?;
        let exact = Rational::parse("0.017453292519943295").ok()?;
        let off = if stated > exact {
            &stated - &exact
        } else {
            &exact - &stated
        };
        if off > Rational::parse("0.000000000001").ok()? {
            return None;
        }
        match params.first() {
            Some(Param::Typed(typed))
                if typed.0 == "PLANE_ANGLE_MEASURE"
                    || typed.0 == "POSITIVE_PLANE_ANGLE_MEASURE" =>
            {
                number(typed.1.first())
            }
            _ => None,
        }
    }

    fn hole_head(
        &self,
        pilot: u64,
        pilot_radius: &Rational,
        head: Option<(&str, u64)>,
    ) -> Result<Option<(HoleHead, Feature<String>)>, String> {
        let diameter = self.hole_attribute(pilot, HEAD_DIAMETER)?;
        let depth = self.hole_attribute(pilot, HEAD_DEPTH)?;
        let angle = self.hole_attribute(pilot, INCLUDED_ANGLE)?;
        let head = match (head, diameter, depth, angle) {
            (Some((COUNTERBORE, aspect)), Some(diameter), Some(depth), None) => (
                HoleHead::Counterbore {
                    diameter: self.hole_length(diameter, HEAD_DIAMETER)?,
                    depth: self.hole_length(depth, HEAD_DEPTH)?,
                },
                aspect,
            ),
            (Some((COUNTERSINK, aspect)), Some(diameter), None, Some(angle)) => (
                HoleHead::Countersink {
                    diameter: self.hole_length(diameter, HEAD_DIAMETER)?,
                    included_angle: self
                        .degrees(angle)
                        .ok_or("the included angle is not in the supported degree unit")?,
                },
                aspect,
            ),
            (None, None, None, None) => return Ok(None),
            _ => return Err("the hole has an unknown or incomplete head".into()),
        };
        if self
            .aspect_params(head.1)
            .and_then(|params| reference(params.get(2)))
            != self
                .aspect_params(pilot)
                .and_then(|params| reference(params.get(2)))
        {
            return Err("the hole's head belongs to another part".into());
        }
        let faces = self
            .used_faces(head.1)?
            .ok_or("the hole head names no face")?;
        let cone = matches!(&head.0, HoleHead::Countersink { .. });
        let shape = self.round_feature(&faces, cone)?;
        // The explicit relationship identifies the head. In a STEP export
        // the two placements round independently, so exact coaxiality is
        // checked against the model on export, not these written coordinates.
        if !cone && shape.radius <= *pilot_radius {
            return Err("the counterbore head is not wider than the pilot".into());
        }
        Ok(Some((head.0, faces)))
    }

    /// The text of a user defined attribute.
    fn attribute_text(&self, property: u64) -> Option<String> {
        let mut text = None;
        for (_, uses) in self.sharing_at(property, "PROPERTY_DEFINITION_REPRESENTATION", 0) {
            let Some(representation) = reference(uses.get(1)).and_then(|r| self.entity(r)) else {
                continue;
            };
            for item in references(representation.parts[0].1.get(1)) {
                if let Some(item) = self
                    .entity(item)
                    .filter(|e| e.type_name() == "DESCRIPTIVE_REPRESENTATION_ITEM")
                {
                    text = text.or_else(|| string(item.parts[0].1.get(1)));
                }
            }
        }
        text
    }

    fn planar_feature(&self, aspect: u64, owner: u64) -> Result<Feature<String>, String> {
        if self.aspect_params(aspect).and_then(|p| reference(p.get(2))) != Some(owner) {
            return Err("a planar dimension's face group belongs to another part".into());
        }
        let (feature, derived) = self.end(aspect)?;
        if derived
            || !feature.iter().all(|face| {
                self.face_surface(face)
                    .is_some_and(|id| self.has(id, "PLANE"))
            })
        {
            return Err("the dimension needs planar faces, not derived shapes".into());
        }
        Ok(feature)
    }

    fn planar_size(&self, id: u64, aspect: u64, name: &str) -> Result<Found, String> {
        let owner = self
            .aspect_params(aspect)
            .and_then(|p| reference(p.get(2)))
            .ok_or("the planar size has no owning part")?;
        let links = self.sharing_at(aspect, "SHAPE_ASPECT_RELATIONSHIP", 2);
        let side = |role| {
            let mut found = links
                .iter()
                .filter(|(_, p)| matches!(p.first(), Some(Param::Str(name)) if name == role));
            let (_, params) = found
                .next()
                .ok_or_else(|| format!("the planar size has no {role}"))?;
            let target = reference(params.get(3))
                .filter(|target| *target != aspect)
                .ok_or("a planar size side names no separate face group")?;
            if found.next().is_some() {
                return Err(format!("the planar size has more than one {role}"));
            }
            self.planar_feature(target, owner)
        };
        let sides = [side(FIRST_SIDE)?, side(SECOND_SIDE)?];
        let (nominal, limits) = self.dimension_value(id)?;
        let nominal = nominal.ok_or("the planar size has no nominal length with a known unit")?;
        let attribute = |name| {
            self.hole_attribute(aspect, name)?
                .ok_or_else(|| format!("the planar size has no `{name}` attribute"))
        };
        let kind = match name {
            WIDTH => ItemKind::Width {
                flats: sides,
                limits,
                nominal: Some(nominal),
            },
            CHAMFER | EDGE_BREAK => {
                if limits.is_some() {
                    return Err("the bevel size carries unsupported dimensional limits".into());
                }
                let bevel = self.planar_feature(aspect, owner)?;
                if name == CHAMFER {
                    ItemKind::Chamfer {
                        bevel,
                        sides,
                        nominal: Some(ChamferNominal {
                            setback_mm: nominal,
                            angle_deg: self
                                .degrees(attribute(BEVEL_ANGLE)?)
                                .ok_or("the bevel angle is not in the supported degree unit")?,
                        }),
                    }
                } else {
                    ItemKind::EdgeBreak {
                        bevel,
                        sides,
                        min_mm: self.hole_length(attribute(MIN_SETBACK)?, MIN_SETBACK)?,
                        max_mm: self.hole_length(attribute(MAX_SETBACK)?, MAX_SETBACK)?,
                        nominal: Some(nominal),
                    }
                }
            }
            _ => unreachable!("planar size was selected by its name"),
        };
        Ok(Found {
            order: id,
            datum_sources: Vec::new(),
            name: self.id_attribute(id),
            kind,
        })
    }

    fn size(&self, id: u64, params: &[Param]) -> Result<Found, String> {
        let name = string(params.get(1)).unwrap_or_default();
        let mut kind = match name.as_str() {
            WIDTH | CHAMFER | EDGE_BREAK => {
                let aspect = reference(params.first()).ok_or("it names no feature")?;
                return self.planar_size(id, aspect, &name);
            }
            "diameter" => SizeKind::Diameter,
            "radius" => SizeKind::Radius,
            other => return Err(format!("a `{other}` size is not read")),
        };
        let aspect = reference(params.first()).ok_or("it names no feature")?;
        let (nominal, limits) = self.dimension_value(id)?;
        let is_hole = self
            .aspect_params(aspect)
            .and_then(|params| string(params.first()))
            .as_deref()
            == Some(HOLE_PILOT);
        let relationships = self.sharing_at(aspect, "SHAPE_ASPECT_RELATIONSHIP", 2);
        let mut heads = relationships
            .iter()
            .filter_map(|(_, params)| match params.first() {
                Some(Param::Str(kind)) if matches!(kind.as_str(), COUNTERBORE | COUNTERSINK) => {
                    Some((kind.as_str(), reference(params.get(3))))
                }
                _ => None,
            });
        let depth = self.hole_attribute(aspect, HOLE_DEPTH)?;
        let through = depth.is_some_and(|value| self.hole_text(value).as_deref() == Some(THROUGH));
        let drill = depth.filter(|_| !through);
        let thread = self
            .hole_attribute(aspect, THREAD)?
            .map(|value| {
                self.hole_text(value)
                    .ok_or("the thread designation is not text")
            })
            .transpose()?;
        let thread_depth = self.hole_attribute(aspect, THREAD_DEPTH)?;
        let mut features;
        if is_hole {
            if kind != SizeKind::Diameter || nominal.is_none() {
                return Err("the hole has no readable pilot diameter".into());
            }
            let head = match (heads.next(), relationships.len()) {
                (None, 0) => None,
                (Some((kind, Some(id))), 1) => Some((kind, id)),
                _ => return Err("the hole has an unknown or ambiguous head relationship".into()),
            };
            let pilot = self
                .used_faces(aspect)?
                .ok_or("the hole pilot names no face")?;
            let shape = self.round_feature(&pilot, false)?;
            let head = self.hole_head(aspect, &shape.radius, head)?;
            if let Some((head, _)) = &head {
                let diameter = match head {
                    HoleHead::Counterbore { diameter, .. }
                    | HoleHead::Countersink { diameter, .. } => diameter,
                };
                if nominal.as_ref().is_some_and(|pilot| diameter <= pilot) {
                    return Err("the head diameter must be larger than the pilot".into());
                }
            }
            features = vec![pilot];
            let head = head.map(|(head, faces)| {
                features.push(faces);
                head
            });
            kind = SizeKind::Hole(Box::new(HoleSize {
                head,
                drill_depth: drill
                    .map(|id| self.hole_length(id, HOLE_DEPTH))
                    .transpose()?,
                thread_depth: thread_depth
                    .map(|id| self.hole_length(id, THREAD_DEPTH))
                    .transpose()?,
            }));
        } else {
            if heads.next().is_some() || drill.is_some() || thread_depth.is_some() {
                return Err(
                    "the size carries hole information without a supported pilot aspect".into(),
                );
            }
            features = self.features(aspect, 0)?;
            let mut radius = None;
            for feature in &features {
                let next = self.round_feature(feature, false)?.radius;
                if radius.as_ref().is_some_and(|radius| *radius != next) {
                    return Err("the size groups features of different diameters".into());
                }
                radius = Some(next);
            }
        }
        Ok(Found {
            order: id,
            datum_sources: Vec::new(),
            name: self.id_attribute(id),
            kind: ItemKind::Size(Size {
                kind,
                features,
                limits,
                through,
                thread,
                nominal,
            }),
        })
    }

    /// One end of a distance: its faces, and whether it is their middle.
    fn end(&self, aspect: u64) -> Result<(Feature<String>, bool), String> {
        if self.has(aspect, "CENTRE_OF_SYMMETRY") {
            let mut faces = Vec::new();
            for user in self.sharing.get(&aspect).map_or(&[][..], Vec::as_slice) {
                if self.entity(*user).map(Entity::type_name)
                    != Some("SHAPE_ASPECT_DERIVING_RELATIONSHIP")
                {
                    continue;
                }
                if let Some((_, relating, related)) = self.relationship(*user)
                    && relating == aspect
                {
                    faces.extend(self.one_feature(related)?);
                }
            }
            if faces.len() != 2 {
                return Err("its centre is not taken between two faces".into());
            }
            return Ok((faces, true));
        }
        for derived in [
            "DERIVED_SHAPE_ASPECT",
            "APEX",
            "GEOMETRIC_ALIGNMENT",
            "PERPENDICULAR_TO",
            "EXTENSION",
            "TANGENT",
            "PARALLEL_OFFSET",
        ] {
            if self.has(aspect, derived) {
                return Err(format!("it ends on a derived shape ({derived})"));
            }
        }
        Ok((self.one_feature(aspect)?, false))
    }

    fn location(&self, id: u64) -> Result<Found, String> {
        let (name, relating, related) = self.relationship(id).ok_or("it names no two features")?;
        let sides = name
            .strip_prefix("linear distance")
            .ok_or_else(|| format!("a `{name}` is not read"))?;
        let sides: Vec<&str> = sides.split_whitespace().collect();
        let (from_faces, from_middle) = self.end(relating)?;
        let (to_faces, to_middle) = self.end(related)?;
        let from_round = from_faces.first().is_some_and(|face| self.round(face));
        let to_round = to_faces.first().is_some_and(|face| self.round(face));
        let (from_side, to_side) = match (sides.as_slice(), from_round, to_round) {
            ([], _, _) => ("centre", "centre"),
            ([a, b], _, _) => (*a, *b),
            ([a], true, false) => (*a, "centre"),
            ([a], false, true) => ("centre", *a),
            _ => {
                return Err(format!(
                    "the distance name `{name}` does not fit its features"
                ));
            }
        };
        let at = |side: &str, middle: bool| match (side, middle) {
            ("centre", true) => Ok(At::Middle),
            ("centre", false) => Ok(At::Feature),
            ("inner", false) => Ok(At::Inner),
            ("outer", false) => Ok(At::Outer),
            _ => Err(format!(
                "the distance name `{name}` does not fit its features"
            )),
        };
        let (nominal, limits) = self.dimension_value(id)?;
        Ok(Found {
            order: id,
            datum_sources: Vec::new(),
            name: self.id_attribute(id),
            kind: ItemKind::Location(Location {
                from: Anchor {
                    feature: from_faces,
                    at: at(from_side, from_middle)?,
                },
                to: Anchor {
                    feature: to_faces,
                    at: at(to_side, to_middle)?,
                },
                limits,
                nominal,
            }),
        })
    }

    fn basic_angle(&self, id: u64, params: &[Param]) -> Result<Found, String> {
        let (name, a, b) = self.relationship(id).ok_or("it names no two planes")?;
        // CAx-IF says `angular distance`; NIST's D2MI files say `full angle dimension`.
        if name != "angular distance" && name != "full angle dimension" {
            return Err(format!("a `{name}` angular location is not read"));
        }
        let (nominal, limits) = self.dimension_value_as(id, |reader, measure| {
            let params = reader.entity(measure)?.part("REPRESENTATION_ITEM")?;
            Some((string(params.first())?, reader.degrees(measure)?))
        })?;
        if limits != Some(Limits::Basic) {
            return Err("the angle is not a basic (theoretical) dimension".into());
        }
        let nominal = nominal.ok_or("the basic angle is not in the supported degree unit")?;
        let selection = if params.len() == 1 {
            params.first()
        } else {
            params.get(4)
        };
        if !matches!(selection, Some(Param::Enum(relator)) if match relator.as_str() {
            "SMALL" => nominal < Rational::from_i64(90),
            "EQUAL" => nominal == Rational::from_i64(90),
            "LARGE" => nominal > Rational::from_i64(90),
            _ => false,
        }) {
            return Err("the angle selection does not agree with the stated angle".into());
        }
        let owner = self
            .aspect_params(a)
            .and_then(|p| reference(p.get(2)))
            .ok_or("the angular location has no owning part")?;
        Ok(Found {
            order: id,
            datum_sources: Vec::new(),
            name: self.id_attribute(id),
            kind: ItemKind::BasicAngle {
                planes: [
                    self.planar_feature(a, owner)?,
                    self.planar_feature(b, owner)?,
                ],
                nominal: Some(nominal),
            },
        })
    }

    fn datum_refs(&self, systems: &[u64], owner: u64) -> Result<Vec<(DatumRef, u64)>, String> {
        let resolve = |param| -> Result<(String, u64), String> {
            let datum = reference(param).ok_or("a datum reference names no datum")?;
            let letter = self
                .datum_letter(datum)
                .ok_or("it refers to a common or unreadable datum")?;
            if self
                .entity(datum)
                .and_then(|e| reference(e.parts[0].1.get(2)))
                != Some(owner)
            {
                return Err("a datum reference belongs to another part".into());
            }
            self.datum_carrier(datum)?;
            Ok((letter, datum))
        };
        if let [system] = systems
            && let Some(fields) = self
                .entity(*system)
                .filter(|entity| entity.parts.len() == 1)
                .and_then(|entity| entity.part("DATUM_SYSTEM"))
        {
            if fields.len() != 5 || reference(fields.get(2)) != Some(owner) {
                return Err("its datum system has an invalid shape or attributes".into());
            }
            let compartments = reference_list(fields.get(4))
                .filter(|refs| refs.len() <= 3)
                .ok_or("its datum system needs one to three distinct ordered compartments")?;
            return compartments
                .into_iter()
                .map(|compartment| {
                    let fields = self
                        .entity(compartment)
                        .filter(|entity| entity.parts.len() == 1)
                        .and_then(|entity| entity.part("DATUM_REFERENCE_COMPARTMENT"))
                        .ok_or("a datum reference is not a single compartment")?;
                    // Its name, description, flag and identifier only label it.
                    let [_, _, shape, Param::Enum(_), datum, modifiers] = fields else {
                        return Err("a datum reference compartment has invalid attributes".into());
                    };
                    if reference(Some(shape)) != Some(owner)
                        || self.sharing_at(compartment, "DATUM_SYSTEM", 4).len() != 1
                    {
                        return Err(
                            "a datum reference compartment has invalid attributes or ownership"
                                .into(),
                        );
                    }
                    let material = datum_boundary(modifiers)?;
                    let (letter, datum) = resolve(Some(datum))?;
                    Ok((DatumRef { letter, material }, datum))
                })
                .collect();
        }
        let mut ranked = Vec::new();
        for system in systems {
            let fields = self
                .entity(*system)
                .filter(|entity| entity.parts.len() == 1)
                .and_then(|entity| entity.part("DATUM_REFERENCE"))
                .ok_or("a tolerance needs one datum system or ranked datum references")?;
            let [Param::Number(rank), datum] = fields else {
                return Err("a legacy datum reference has invalid attributes".into());
            };
            let rank = rank
                .text()
                .parse::<usize>()
                .map_err(|_| "a datum's precedence is not an integer")?;
            let (letter, datum) = resolve(Some(datum))?;
            ranked.push((rank, DatumRef::new(&letter), datum));
        }
        ranked.sort_by_key(|(rank, _, _)| *rank);
        if ranked
            .iter()
            .enumerate()
            .any(|(index, (rank, _, _))| *rank != index + 1)
        {
            return Err("datum precedence must be distinct and start at one".into());
        }
        Ok(ranked
            .into_iter()
            .map(|(_, reference, datum)| (reference, datum))
            .collect())
    }

    /// One geometric tolerance entity as the file states it.
    fn segment(&self, id: u64, characteristic: Characteristic) -> Result<Segment, String> {
        let entity = self.entity(id).ok_or("it is missing")?;
        let own = characteristic.entity();
        let mut seen = BTreeSet::new();
        for (part, _) in &entity.parts {
            let known = [
                own,
                "GEOMETRIC_TOLERANCE",
                "GEOMETRIC_TOLERANCE_WITH_DATUM_REFERENCE",
                "GEOMETRIC_TOLERANCE_WITH_MODIFIERS",
                "MODIFIED_GEOMETRIC_TOLERANCE",
            ];
            if !seen.insert(part.as_str()) {
                return Err(format!("it states {part} more than once"));
            }
            if !known.contains(&part.as_str()) {
                return Err(format!("it is also a {part}"));
            }
        }
        let simple = entity.parts.len() == 1;
        let base = match entity.part("GEOMETRIC_TOLERANCE") {
            Some(params) => params,
            None if simple => entity.parts[0].1.as_slice(),
            None => return Err("it has no tolerance values".into()),
        };
        let datum_part = entity.part("GEOMETRIC_TOLERANCE_WITH_DATUM_REFERENCE");
        let (base_count, datum_field) = match (simple, datum_part, characteristic.datum_use()) {
            (true, None, catallax_step::pmi::DatumUse::Required) => (5, base.get(4)),
            (true, None, _) => (4, None),
            (false, Some([field]), _) => (4, Some(field)),
            (false, None, catallax_step::pmi::DatumUse::Required) => {
                return Err("it lacks its datum reference attributes".into());
            }
            (false, None, _) => (4, None),
            _ => return Err("its datum reference has invalid attributes".into()),
        };
        if base.len() != base_count || (!simple && entity.part(own) != Some(&[])) {
            return Err("its geometric tolerance has invalid attributes".into());
        }
        let systems = match datum_field {
            Some(field) => {
                reference_list(Some(field)).ok_or("it has an invalid datum reference aggregate")?
            }
            None => Vec::new(),
        };
        let mut material = None;
        let mut has_modifier = false;
        for part in [
            "GEOMETRIC_TOLERANCE_WITH_MODIFIERS",
            "MODIFIED_GEOMETRIC_TOLERANCE",
        ] {
            let Some(params) = entity.part(part) else {
                continue;
            };
            let [modifiers] = params else {
                return Err("it has an unreadable modifier".into());
            };
            let modifiers = match modifiers {
                Param::List(items)
                    if part == "GEOMETRIC_TOLERANCE_WITH_MODIFIERS" && !items.is_empty() =>
                {
                    items.as_slice()
                }
                Param::Enum(_) if part == "MODIFIED_GEOMETRIC_TOLERANCE" => {
                    std::slice::from_ref(modifiers)
                }
                _ => return Err("it has an unreadable modifier".into()),
            };
            for modifier in modifiers {
                let Param::Enum(name) = modifier else {
                    return Err("it has an unreadable modifier".into());
                };
                if std::mem::replace(&mut has_modifier, true) {
                    return Err("its material modifier is stated more than once".into());
                }
                material = Some(match name.as_str() {
                    "MAXIMUM_MATERIAL_REQUIREMENT" | "MAXIMUM_MATERIAL_CONDITION" => {
                        MaterialCondition::Maximum
                    }
                    "LEAST_MATERIAL_REQUIREMENT" | "LEAST_MATERIAL_CONDITION" => {
                        MaterialCondition::Least
                    }
                    "REGARDLESS_OF_FEATURE_SIZE" => continue,
                    other => return Err(format!("it has the modifier {other}")),
                });
            }
        }
        let value = reference(base.get(2))
            .and_then(|measure| self.length(measure))
            .map(|(_, value)| value)
            .ok_or("it has no length value")?;
        let target = reference(base.get(3)).ok_or("it names no feature")?;
        let target = match self.entity(target) {
            Some(entity) if entity.type_name() == "DIMENSIONAL_SIZE" => {
                reference(entity.parts[0].1.first()).ok_or("it names no feature")?
            }
            Some(entity) if entity.type_name() == "PRODUCT_DEFINITION_SHAPE" => {
                return Err("it applies to the whole part".into());
            }
            Some(_) if self.aspect_params(target).is_some() => target,
            _ => return Err("it is not attached to a feature".into()),
        };
        let datums = if systems.is_empty() {
            Vec::new()
        } else {
            let owner = self
                .aspect_params(target)
                .and_then(|fields| reference(fields.get(2)))
                .ok_or("the controlled feature has no owning part")?;
            self.datum_refs(&systems, owner)?
        };
        let mut zones = Vec::new();
        for user in self.sharing.get(&id).into_iter().flatten() {
            let Some(zone) = self.entity(*user) else {
                continue;
            };
            let simple = zone.parts.len() == 1;
            let specialized = [
                "DIRECTED_TOLERANCE_ZONE",
                "ORIENTED_TOLERANCE_ZONE",
                "DIRECTION_FEATURE_TOLERANCE_ZONE",
                "TOLERANCE_ZONE_WITH_DATUM",
            ];
            let fields = match zone.part("TOLERANCE_ZONE") {
                Some(fields) => fields,
                None if simple && specialized.contains(&zone.type_name()) => {
                    zone.parts[0].1.as_slice()
                }
                None if specialized.iter().any(|kind| zone.part(kind).is_some()) => {
                    return Err("its tolerance zone has unsupported shape attributes".into());
                }
                _ => continue,
            };
            let defining = if simple { 4 } else { 0 };
            let shape = if simple && zone.type_name() == "TOLERANCE_ZONE" {
                fields.get(..4)
            } else if !simple && zone.parts.len() == 2 {
                zone.part("SHAPE_ASPECT")
            } else {
                None
            };
            let Some(
                [
                    Param::Str(_),
                    Param::Str(_) | Param::Unset,
                    owner,
                    Param::Enum(flag),
                ],
            ) = shape
            else {
                return Err("its tolerance zone has unsupported shape attributes".into());
            };
            if !matches!(flag.as_str(), "T" | "F" | "U")
                || reference(Some(owner)).filter(|id| self.has(*id, "PRODUCT_DEFINITION_SHAPE"))
                    != self.aspect_params(target).and_then(|p| reference(p.get(2)))
                || reference(Some(owner)).is_none()
            {
                return Err("its tolerance zone has invalid ownership or flag".into());
            }
            let members = reference_list(fields.get(defining))
                .ok_or("its zone has an invalid defining tolerance list")?;
            if fields.len() != defining + 2
                || !members.contains(&id)
                || members.into_iter().any(|member| {
                    self.entity(member).is_none_or(|entity| {
                        !entity.parts.iter().any(|(kind, _)| {
                            kind == "GEOMETRIC_TOLERANCE"
                                || Characteristic::of_entity(kind).is_some()
                        })
                    })
                })
            {
                return Err("its zone has an invalid defining tolerance list".into());
            }
            zones.push((*user, reference(fields.get(defining + 1))));
        }
        if zones.len() > 1 {
            return Err("it has more than one tolerance zone".into());
        }
        let mut zone_form = ZoneForm::Other;
        let mut projected = None;
        if let [(zone, form)] = zones.as_slice() {
            let form = form
                .and_then(|form| self.entity(form))
                .and_then(|form| form.part("TOLERANCE_ZONE_FORM"))
                .and_then(|form| match form {
                    [Param::Str(label)] => decode(label),
                    _ => None,
                })
                .ok_or("its zone has no readable form")?;
            zone_form = match form.as_str() {
                "cylindrical or circular" | "within a cylinder" => ZoneForm::Cylinder,
                "within a circle" => ZoneForm::Circle,
                "spherical" | "within a sphere" => return Err("its zone is a sphere".into()),
                _ => ZoneForm::Other,
            };
            projected = self.projected_definition(*zone)?;
            if projected.is_some() && !matches!(zone_form, ZoneForm::Cylinder) {
                return Err("its projected zone needs a cylindrical zone".into());
            }
        }
        let name = string(base.first())
            .filter(|name| !name.is_empty())
            .or_else(|| self.id_attribute(id));
        Ok(Segment {
            value,
            zone_form,
            material,
            datums,
            target,
            projected,
            name,
        })
    }

    fn projected_definition(&self, zone: u64) -> Result<Option<(Rational, u64)>, String> {
        let mut projected = None;
        for user in self.sharing.get(&zone).into_iter().flatten() {
            let Some(entity) = self.entity(*user) else {
                continue;
            };
            let kind = entity.type_name();
            let simple = entity.parts.len() == 1;
            let Some(base) = Self::zone_definition_fields(entity) else {
                if entity.part("PROJECTED_ZONE_DEFINITION").is_some() {
                    return Err("its projected zone lacks a tolerance zone definition".into());
                }
                continue;
            };
            if reference(base.first()) != Some(zone) {
                return Err("its projected zone must name one tolerance zone".into());
            }
            let fields = match (simple, kind, entity.part("PROJECTED_ZONE_DEFINITION")) {
                (true, "PROJECTED_ZONE_DEFINITION", _) => base.get(2..),
                (false, _, Some(fields)) if entity.parts.len() == 2 && base.len() == 2 => {
                    Some(fields)
                }
                _ => {
                    return Err(format!(
                        "its zone definition uses {kind}, which is not read"
                    ));
                }
            };
            let Some([start, height]) = fields else {
                return Err("its projected zone has unreadable parameters".into());
            };
            if !matches!(base.get(1), Some(Param::List(bounds)) if bounds.is_empty()) {
                return Err("its projected zone names boundaries, which are not read".into());
            }
            let start = reference(Some(start)).ok_or("its projected zone has no start")?;
            let height = reference(Some(height))
                .and_then(|measure| self.length(measure))
                .map(|(_, value)| value)
                .ok_or("its projected zone's height is not a length with a known unit")?;
            if projected.replace((height, start)).is_some() {
                return Err("it has more than one projected zone".into());
            }
        }
        Ok(projected)
    }

    fn zone_definition_fields(entity: &Entity) -> Option<&[Param]> {
        if entity.parts.len() == 1
            && matches!(
                entity.type_name(),
                "PROJECTED_ZONE_DEFINITION"
                    | "PROJECTED_ZONE_DEFINITION_WITH_OFFSET"
                    | "NON_UNIFORM_ZONE_DEFINITION"
                    | "RUNOUT_ZONE_DEFINITION"
            )
        {
            Some(&entity.parts[0].1)
        } else {
            entity.part("TOLERANCE_ZONE_DEFINITION")
        }
    }

    fn tolerance_relationships(&self, id: u64) -> impl Iterator<Item = &'a [Param]> + '_ {
        self.sharing
            .get(&id)
            .into_iter()
            .flatten()
            .filter_map(|user| self.entity(*user)?.part("GEOMETRIC_TOLERANCE_RELATIONSHIP"))
    }

    fn composite_link(&self, id: u64) -> Result<Option<(u64, u64)>, String> {
        let mut links = self.tolerance_relationships(id);
        let Some(params) = links.next() else {
            return Ok(None);
        };
        let [Param::Str(raw), Param::Str(_) | Param::Unset, upper, lower] = params else {
            return Err("its tolerance relationship has invalid attributes".into());
        };
        let name = decode(raw).ok_or("its tolerance relationship has no readable name")?;
        if name != COMPOSITE {
            return Err(format!(
                "it is in a `{name}` tolerance relationship, which is not read"
            ));
        }
        let upper = reference(Some(upper))
            .filter(|id| self.has(*id, "POSITION_TOLERANCE"))
            .ok_or("its composite frame has no upper position segment")?;
        let lower = reference(Some(lower))
            .filter(|id| self.has(*id, "POSITION_TOLERANCE"))
            .ok_or("its composite frame has no lower position segment")?;
        let other = if id == upper { lower } else { upper };
        if upper == lower
            || (id != upper && id != lower)
            || links.next().is_some()
            || self.tolerance_relationships(other).count() != 1
        {
            return Err("its composite frame does not have two uniquely paired segments".into());
        }
        Ok(Some((upper, lower)))
    }

    /// Whether a datum's feature is a feature of size that can take a
    /// material boundary: one cylinder, or two opposed parallel planes. A
    /// datum that targets set up is not.
    fn datum_feature_of_size(&self, datum: u64) -> bool {
        if !matches!(self.placed_targets(datum), Ok(targets) if targets.is_empty()) {
            return false;
        }
        let Ok(Found {
            kind: ItemKind::Datum(Datum { feature, .. }),
            ..
        }) = self.datum(datum)
        else {
            return false;
        };
        if feature.iter().all(|face| self.round(face)) {
            return self.round_feature(&feature, false).is_ok()
                && self.same_cylinder_material_side(&feature);
        }
        let [a, b] = feature.as_slice() else {
            return false;
        };
        let (Some(a), Some(b)) = (self.outward_plane(a), self.outward_plane(b)) else {
            return false;
        };
        is_zero3(&cross3(&a.1, &b.1))
            && dot3(&a.1, &b.1) < Rational::zero()
            && !dot3(&sub3(&b.0, &a.0), &a.1).is_zero()
    }

    fn position_segment(&self, segment: Segment) -> Result<PositionSegment, String> {
        let mut datums = Vec::with_capacity(segment.datums.len());
        for (reference, datum) in segment.datums {
            if reference.material.is_some() && !self.datum_feature_of_size(datum) {
                return Err(format!(
                    "datum {} is not a feature of size and has no material boundary",
                    reference.letter
                ));
            }
            datums.push(reference);
        }
        if !matches!(segment.zone_form, ZoneForm::Cylinder) {
            return Err("a position control's zone is cylindrical".into());
        }
        Ok(PositionSegment {
            value_mm: segment.value,
            diameter_zone: true,
            material: segment.material,
            datums,
        })
    }

    fn same_cylinder_material_side(&self, feature: &[String]) -> bool {
        let mut sides = feature.iter().map(|face| {
            let id = face.strip_prefix('#')?.parse().ok()?;
            let entity = self.entity(id)?;
            let fields = entity
                .part("ADVANCED_FACE")
                .or_else(|| entity.part("FACE_SURFACE"))?;
            self.effective_face_sense(id, boolean(fields.get(3)?)?)
        });
        sides
            .next()
            .flatten()
            .is_some_and(|first| sides.all(|side| side == Some(first)))
    }

    fn check_position_material(&self, features: &[Feature<String>]) -> Result<(), String> {
        if features.iter().any(|feature| {
            feature.iter().all(|face| self.round(face))
                && !self.same_cylinder_material_side(feature)
        }) {
            return Err("a position feature's cylinder faces have mixed material sides".into());
        }
        Ok(())
    }

    fn position_axes(&self, features: &[Feature<String>]) -> Result<Vec<Placement>, String> {
        features
            .iter()
            .map(|feature| {
                self.round_feature(feature, false)
                    .map(|round| round.axis)
                    .map_err(|_| "a position control's features are each one cylinder".into())
            })
            .collect()
    }

    fn controlled_part(&self, aspect: u64) -> Result<u64, String> {
        self.aspect_params(aspect)
            .and_then(|fields| reference(fields.get(2)))
            .filter(|owner| self.has(*owner, "PRODUCT_DEFINITION_SHAPE"))
            .ok_or_else(|| "the controlled feature has no owning part".into())
    }

    /// A projected zone from where each controlled feature meets the start
    /// faces (recommended practices, section 6.9.2.2). Each feature shares an
    /// edge with exactly one planar start face, whose outward normal gives the
    /// zone's direction.
    fn projection(
        &self,
        target: u64,
        start: u64,
        height_mm: Rational,
        features: &[Feature<String>],
        axes: &[Placement],
    ) -> Result<ProjectedZone<String>, String> {
        let usage = self
            .face_usage(start)?
            .ok_or("its projected zone's start names no face")?;
        if usage.owner != self.controlled_part(target)? {
            return Err("its projected zone's start belongs to another part".into());
        }
        let representations = self.part_representations(usage.owner);
        if self
            .representation_links
            .reaches_outside(usage.owner, &representations)
        {
            return Err("its projected zone's part has unchecked linked geometry".into());
        }
        let scale = self.usage_scale(&usage)?;
        let height_file = &height_mm / &scale;
        let starts = usage.faces;
        let mut trims = BTreeMap::new();
        let solids = self.projection_solids(&representations, &scale, &mut trims)?;
        let edges_for = |face: &str| {
            face.strip_prefix('#')
                .and_then(|id| id.parse::<u64>().ok())
                .and_then(|id| trims.get(&id))
                .ok_or("the projected zone refers to a face outside its checked solids")
        };
        let mut planes = Vec::with_capacity(starts.len());
        for face in &starts {
            let (point, normal) = self
                .outward_plane(face)
                .ok_or("its projected zone starts on a face that is not planar")?;
            planes.push((face, point, normal, edges_for(face)?));
        }
        let mut direction: Option<[Rational; 3]> = None;
        let mut entry_faces = Vec::with_capacity(features.len());
        for (feature, axis) in features.iter().zip(axes) {
            let mut edges = BTreeSet::new();
            for face in feature {
                edges.extend(edges_for(face)?);
            }
            let meeting: Vec<_> = planes
                .iter()
                .filter(|(_, _, _, own)| !own.is_disjoint(&edges))
                .collect();
            let [(face, point, normal, _)] = meeting.as_slice() else {
                return Err(
                    "each controlled feature needs exactly one projected zone start face it meets"
                        .into(),
                );
            };
            match &direction {
                None => direction = Some(normal.clone()),
                Some(first) => {
                    if !is_zero3(&cross3(first, normal)) || dot3(first, normal) <= Rational::zero()
                    {
                        return Err("the projected zone's start faces do not face one way".into());
                    }
                }
            }
            if !is_zero3(&cross3(&axis.axis, normal)) {
                return Err("a controlled axis must be perpendicular to its entry plane".into());
            }
            let offset = &dot3(&sub3(point, &axis.origin), normal) / &dot3(&axis.axis, normal);
            let intersection: [Rational; 3] =
                std::array::from_fn(|i| &axis.origin[i] + &(&offset * &axis.axis[i]));
            self.check_inward_trim(&edges, point, normal)?;
            let entry = face.strip_prefix('#').and_then(|id| id.parse().ok());
            if solids
                .iter()
                .filter(|faces| entry.is_some_and(|id| faces.contains(&id)))
                .count()
                != 1
            {
                return Err("the projected zone entry has no unique owning solid".into());
            }
            for faces in &solids {
                self.check_open_entry(faces, &trims, &intersection, normal, &height_file, &scale)?;
            }
            entry_faces.push((*face).clone());
        }
        if starts.iter().any(|face| !entry_faces.contains(face)) {
            return Err("its projected zone names an unused start face".into());
        }
        Ok(ProjectedZone {
            height_mm,
            direction: direction.ok_or("the position control names no feature")?,
            entry_faces,
        })
    }

    fn projection_solids(
        &self,
        representations: &BTreeSet<u64>,
        scale: &Rational,
        trims: &mut BTreeMap<u64, BTreeSet<u64>>,
    ) -> Result<Vec<BTreeSet<u64>>, String> {
        let unchecked = "its projected zone's part has unchecked geometry";
        let mut seen = BTreeSet::new();
        let mut seen_shells = BTreeSet::new();
        let mut solids = Vec::new();
        for &representation in representations {
            let entity = self.entity(representation).ok_or(unchecked)?;
            if !matches!(
                entity.type_name(),
                "SHAPE_REPRESENTATION" | "ADVANCED_BREP_SHAPE_REPRESENTATION"
            ) {
                return Err(unchecked.into());
            }
            if &self.representation_scale(representation)? != scale {
                return Err("the projected zone's part uses different length units".into());
            }
            for item in reference_list(entity.parts[0].1.get(1)).ok_or(unchecked)? {
                if self.has(item, "AXIS2_PLACEMENT_3D") || !seen.insert(item) {
                    continue;
                }
                let entity = self.entity(item).ok_or(unchecked)?;
                let (outer, voids) = match (entity.type_name(), entity.parts[0].1.as_slice()) {
                    ("MANIFOLD_SOLID_BREP", [_, Param::Ref(outer)]) => (*outer, Vec::new()),
                    ("BREP_WITH_VOIDS", [_, Param::Ref(outer), voids]) => {
                        (*outer, reference_list(Some(voids)).ok_or(unchecked)?)
                    }
                    _ => return Err(unchecked.into()),
                };
                let mut shells = vec![(outer, None)];
                for void in voids {
                    let Some([_, Param::Derived, Param::Ref(shell), sense]) = self
                        .entity(void)
                        .and_then(|e| e.part("ORIENTED_CLOSED_SHELL"))
                    else {
                        return Err(unchecked.into());
                    };
                    if !matches!(sense, Param::Enum(flag) if flag == "T" || flag == "F") {
                        return Err(unchecked.into());
                    }
                    shells.push((*shell, Some(void)));
                }
                let mut faces = BTreeSet::new();
                for (shell, orientation) in shells {
                    let wrappers = self.sharing_at(shell, "ORIENTED_CLOSED_SHELL", 2);
                    if !seen_shells.insert(shell)
                        || wrappers.iter().map(|(id, _)| *id).ne(orientation)
                    {
                        return Err(unchecked.into());
                    }
                    let Some([_, members]) =
                        self.entity(shell).and_then(|e| e.part("CLOSED_SHELL"))
                    else {
                        return Err(unchecked.into());
                    };
                    let members = reference_list(Some(members)).ok_or(unchecked)?;
                    let mut uses = BTreeMap::new();
                    for face in members {
                        if !faces.insert(face)
                            || self.sharing_at(face, "CLOSED_SHELL", 1).len() != 1
                        {
                            return Err(unchecked.into());
                        }
                        let edges = self.face_trim(face).ok_or(unchecked)?;
                        for edge in &edges {
                            let counts = uses.entry(edge.id).or_insert([0usize; 2]);
                            counts[usize::from(edge.forward)] += 1;
                        }
                        trims.insert(face, edges.into_iter().map(|edge| edge.id).collect());
                    }
                    if uses.values().any(|counts| *counts != [1, 1]) {
                        return Err("the projected zone's part has an open or inconsistently oriented shell".into());
                    }
                }
                solids.push(faces);
            }
        }
        Ok(solids)
    }

    /// The length unit, in millimetres, of the representation that ties an
    /// aspect to its faces.
    fn usage_scale(&self, usage: &FaceUsage) -> Result<Rational, String> {
        let mut scale: Option<Rational> = None;
        for &representation in &usage.representations {
            let unit = self.representation_scale(representation)?;
            if scale.as_ref().is_some_and(|known| known != &unit) {
                return Err("its faces are named through different length units".into());
            }
            scale = Some(unit);
        }
        scale.ok_or_else(|| "its faces have no known length unit".into())
    }

    fn check_inward_trim(
        &self,
        edges: &BTreeSet<u64>,
        origin: &[Rational; 3],
        normal: &[Rational; 3],
    ) -> Result<(), String> {
        let unknown = "the cylinder's axial trim cannot be checked";
        let mut inward = false;
        let mut check = |point: &[Rational; 3]| -> Result<(), String> {
            let distance = dot3(&sub3(point, origin), normal);
            if distance > Rational::zero() {
                return Err("the projected zone points back into its controlled cylinder".into());
            }
            inward |= distance < Rational::zero();
            Ok(())
        };
        for id in edges {
            let edge = self
                .entity(*id)
                .and_then(|entity| entity.part("EDGE_CURVE"))
                .ok_or(unknown)?;
            let curve = self
                .trim_curve(reference(edge.get(3)).ok_or(unknown)?)
                .ok_or(unknown)?;
            if curve.part("LINE").is_some() {
                for vertex in [edge.get(1), edge.get(2)] {
                    let point = reference(vertex)
                        .and_then(|id| self.entity(id)?.part("VERTEX_POINT"))
                        .and_then(|fields| reference(fields.get(1)))
                        .and_then(|id| self.point_coordinates(id))
                        .ok_or(unknown)?;
                    check(&point)?;
                }
            } else {
                let circle = curve
                    .part("CIRCLE")
                    .and_then(|p| reference(p.get(1)))
                    .and_then(|id| self.placement(id))
                    .ok_or(unknown)?;
                if !is_zero3(&cross3(&circle.axis, normal)) {
                    return Err(unknown.into());
                }
                check(&circle.origin)?;
            }
        }
        if !inward {
            return Err(unknown.into());
        }
        Ok(())
    }

    fn surface_ball(&self, surface: u64) -> Option<(Point3, Real)> {
        let entity = self.entity(surface)?;
        let radius = |param| number(param).filter(|r| *r > Rational::zero());
        let (frame, radius) = if let Some(fields) = entity.part("SPHERICAL_SURFACE") {
            (fields.get(1), radius(fields.get(2))?)
        } else {
            let fields = entity.part("TOROIDAL_SURFACE")?;
            (
                fields.get(1),
                radius(fields.get(2))? + radius(fields.get(3))?,
            )
        };
        let [x, y, z] = self
            .placement(reference(frame)?)?
            .origin
            .map(Real::from_rational);
        Some((Point3::new(x, y, z), Real::from_rational(&radius * &radius)))
    }

    fn check_open_entry(
        &self,
        faces: &BTreeSet<u64>,
        trims: &BTreeMap<u64, BTreeSet<u64>>,
        intersection: &[Rational; 3],
        normal: &[Rational; 3],
        height: &Rational,
        scale: &Rational,
    ) -> Result<(), String> {
        let unknown = "the projected zone's exterior start cannot be proved";
        let point = |p: [Rational; 3]| {
            let [x, y, z] = p.map(Real::from_rational);
            Point3::new(x, y, z)
        };
        let vector = |p: [Rational; 3]| {
            let [x, y, z] = p.map(Real::from_rational);
            Vector3::new(x, y, z)
        };
        let at = point(intersection.clone());
        let direction = vector(normal.clone());
        let span = ZoneSpan::new(at, direction.clone(), &Real::from_rational(height.clone()));
        let mut dec = Decider::default();
        let detail = |error: Refusal| error.detail;
        if span
            .misses_solid_ball(
                faces.iter().map(|face| {
                    let surface = self.entity(*face)?.part("ADVANCED_FACE")?;
                    self.surface_ball(reference(surface.get(2))?)
                }),
                &mut dec,
            )
            .map_err(detail)?
        {
            return Ok(());
        }
        let mut crossings = Vec::new();
        for &id in faces {
            let face = format!("#{id}");
            let surface = self.face_surface(&face).ok_or(unknown)?;
            if self.has(surface, "PLANE") {
                let placement = self.planar_placement(surface).ok_or(unknown)?;
                let plane = Plane {
                    origin: point(placement.origin),
                    normal: vector(placement.axis),
                    ref_dir: direction.clone(),
                };
                match span.plane_meeting(&plane, &mut dec).map_err(detail)? {
                    PlaneMeeting::Miss => continue,
                    PlaneMeeting::Coplanar => {
                        if span
                            .misses_coplanar(
                                &self
                                    .face_boundary_in_units(&face, &Rational::one(), scale)
                                    .ok_or(unknown)?,
                                &mut dec,
                            )
                            .map_err(detail)?
                        {
                            continue;
                        }
                    }
                    PlaneMeeting::Within(hit) => {
                        let boundary = self
                            .face_boundary_in_units(&face, &Rational::one(), scale)
                            .ok_or(unknown)?;
                        if boundary.contains(&hit, &mut dec).map_err(detail)? {
                            return Err("its projected zone's axis meets a closed end".into());
                        }
                        continue;
                    }
                    PlaneMeeting::Beyond(t, hit) => {
                        // A trim or side this check cannot read past the
                        // zone's end matters only if it could come first.
                        let Some(boundary) =
                            self.face_boundary_in_units(&face, &Rational::one(), scale)
                        else {
                            crossings.push(Crossing::From(t));
                            continue;
                        };
                        if boundary.contains(&hit, &mut dec).map_err(detail)? {
                            crossings.push(match self.outward_plane(&face) {
                                Some((_, axis)) => Crossing::At {
                                    t,
                                    exiting: dot3(&axis, normal) > Rational::zero(),
                                },
                                None => Crossing::From(t),
                            });
                        }
                        continue;
                    }
                }
            }
            let mut sides = Vec::new();
            for &edge_id in &trims[&id] {
                let edge = self
                    .entity(edge_id)
                    .and_then(|edge| edge.part("EDGE_CURVE"))
                    .ok_or(unknown)?;
                let curve = self
                    .trim_curve(reference(edge.get(3)).ok_or(unknown)?)
                    .ok_or(unknown)?;
                if curve.part("LINE").is_some() {
                    for vertex in [edge.get(1), edge.get(2)] {
                        let end = reference(vertex)
                            .and_then(|id| self.entity(id)?.part("VERTEX_POINT"))
                            .and_then(|fields| reference(fields.get(1)))
                            .and_then(|id| self.point_coordinates(id))
                            .ok_or(unknown)?;
                        sides.push(span.point_side(&point(end), &mut dec).map_err(detail)?);
                    }
                } else if let Some(circle) = curve.part("CIRCLE") {
                    let frame = reference(circle.get(1))
                        .and_then(|id| self.placement(id))
                        .ok_or(unknown)?;
                    let radius = number(circle.get(2))
                        .filter(|radius| *radius > Rational::zero())
                        .ok_or(unknown)?;
                    sides.push(
                        span.circle_side(
                            &point(frame.origin),
                            &vector(frame.axis),
                            &Real::from_rational(&radius * &radius),
                            &mut dec,
                        )
                        .map_err(detail)?,
                    );
                } else {
                    sides.push(None);
                }
            }
            let cylinder = if self.has(surface, "CYLINDRICAL_SURFACE") {
                let round = self.read_round(surface, false).ok_or(unknown)?;
                Some(catallax_shapes::Cylinder {
                    origin: point(round.axis.origin),
                    axis: vector(round.axis.axis),
                    ref_dir: vector(round.axis.reference),
                    radius_sq: Real::from_rational(&round.radius * &round.radius),
                })
            } else {
                None
            };
            let ball = self.surface_ball(surface);
            let trim = if self.has(surface, "PLANE")
                || cylinder
                    .as_ref()
                    .map(|cylinder| span.cylinder_extrema_on_trim(cylinder, &mut dec))
                    .transpose()
                    .map_err(detail)?
                    .unwrap_or(false)
            {
                ZoneSpan::trim_side(&sides, &mut dec).map_err(detail)?
            } else if let Some(cone) = self.read_round(surface, true)
                && cone.radius.is_zero()
            {
                let apex = point(cone.axis.origin);
                span.cone_trim_side(&sides, &apex, &mut dec)
                    .map_err(detail)?
            } else {
                None
            };
            if matches!(trim, Some(Side::Behind { .. })) {
                continue;
            }
            let clear = matches!(trim, Some(Side::Beyond(_)))
                || match (&cylinder, &ball) {
                    (Some(cylinder), _) => {
                        span.misses_cylinder(cylinder, &mut dec).map_err(detail)?
                    }
                    (_, Some((centre, radius_sq))) => span
                        .misses_ball(centre, radius_sq, &mut dec)
                        .map_err(detail)?,
                    _ => false,
                };
            if !clear {
                return Err(unknown.into());
            }
            let from = match (&cylinder, &ball) {
                (Some(cylinder), _) => span.cylinder_beyond(cylinder, &mut dec).map_err(detail)?,
                (_, Some((centre, radius_sq))) => span
                    .ball_beyond(centre, radius_sq, &mut dec)
                    .map_err(detail)?,
                _ => Some(span.reach()),
            };
            crossings.extend(ZoneSpan::crossing_bound(from, trim, &mut dec).map_err(detail)?);
        }
        match ZoneSpan::starts_free(&crossings, &mut dec).map_err(detail)? {
            Some(true) => {}
            Some(false) => return Err("its projected zone's axis starts inside the part".into()),
            None => return Err(unknown.into()),
        }
        Ok(())
    }

    fn tolerance(
        &self,
        id: u64,
        characteristic: Characteristic,
        lower: Option<u64>,
    ) -> Result<Found, String> {
        let upper = self.segment(id, characteristic)?;
        if let Some(lower) = lower {
            return self.composite(id, characteristic, upper, lower);
        }
        if !characteristic.supports_asme_2018() && self.aspect_has_asme_standard(upper.target) {
            return Err(format!(
                "this tolerance is not supported under {COMPOSITE_STANDARD}"
            ));
        }
        let datum_sources = upper.datums.iter().map(|(_, source)| *source).collect();
        let boundary = upper
            .datums
            .iter()
            .any(|(reference, _)| reference.material.is_some());
        let features = self.features(upper.target, 0)?;
        if characteristic == Characteristic::Position && (upper.projected.is_some() || boundary) {
            if upper.material.is_some() {
                self.check_position_material(&features)?;
            }
            let axes = self.position_axes(&features)?;
            let projected_zone = match &upper.projected {
                Some((height, start)) => {
                    Some(self.projection(upper.target, *start, height.clone(), &features, &axes)?)
                }
                None => None,
            };
            let name = upper.name.clone();
            return Ok(Found {
                order: id,
                datum_sources,
                name,
                kind: ItemKind::Position(PositionControl {
                    features,
                    frame: PositionFrame::Single {
                        segment: self.position_segment(upper)?,
                        projected_zone,
                    },
                }),
            });
        }
        if boundary {
            return Err("a datum reference has a modifier".into());
        }
        if upper.projected.is_some() {
            return Err("only a position tolerance's projected zone is read".into());
        }
        Ok(Found {
            order: id,
            datum_sources,
            kind: ItemKind::Tolerance(GeometricTolerance {
                characteristic,
                value: upper.value,
                diameter_zone: matches!(upper.zone_form, ZoneForm::Cylinder | ZoneForm::Circle),
                material: upper.material,
                datums: upper
                    .datums
                    .into_iter()
                    .map(|(reference, _)| reference.letter)
                    .collect(),
                features,
            }),
            name: upper.name,
        })
    }

    fn aspect_has_asme_standard(&self, target: u64) -> bool {
        let Some(product) = self
            .aspect_params(target)
            .and_then(|p| reference(p.get(2)))
            .and_then(|shape| self.entity(shape)?.part("PRODUCT_DEFINITION_SHAPE"))
            .and_then(|shape| reference(shape.get(2)))
        else {
            return false;
        };
        self.has_asme_standard(product)
    }

    fn has_asme_standard(&self, product: u64) -> bool {
        let mut standards = BTreeSet::new();
        for (_, fields) in self.sharing_at(product, "PRODUCT_DEFINITION_CONTEXT_ASSOCIATION", 0) {
            let Some(context) = reference(fields.get(1)) else {
                continue;
            };
            let application = self
                .entity(context)
                .and_then(|e| e.part("PRODUCT_DEFINITION_CONTEXT"))
                .and_then(|p| reference(p.get(1)))
                .and_then(|id| self.entity(id)?.part("APPLICATION_CONTEXT"))
                .and_then(|p| string(p.first()));
            if application.as_deref()
                != Some("geometrical dimensioning and tolerancing representation")
            {
                continue;
            }
            for (_, fields) in self.sharing_at(context, "APPLIED_DOCUMENT_REFERENCE", 2) {
                let Some(name) = reference(fields.first())
                    .and_then(|id| self.entity(id)?.part("DOCUMENT"))
                    .and_then(|p| string(p.first()))
                else {
                    return false;
                };
                standards.insert(name);
            }
        }
        standards.len() == 1 && standards.contains(COMPOSITE_STANDARD)
    }

    /// A composite position frame: the upper segment `id` and the lower one
    /// its `composite` relationship names (section 6.9.9).
    fn composite(
        &self,
        id: u64,
        characteristic: Characteristic,
        upper: Segment,
        lower: u64,
    ) -> Result<Found, String> {
        if characteristic != Characteristic::Position
            || self
                .entity(lower)
                .and_then(|entity| entity.part("POSITION_TOLERANCE"))
                .is_none()
        {
            return Err("only a composite position frame is read".into());
        }
        let lower = self
            .segment(lower, Characteristic::Position)
            .map_err(|reason| format!("its lower segment #{lower}: {reason}"))?;
        if upper.projected.is_some() || lower.projected.is_some() {
            return Err("a composite frame with a projected zone is not read".into());
        }
        if self.controlled_part(upper.target)? != self.controlled_part(lower.target)? {
            return Err("the composite frame's segments belong to different parts".into());
        }
        if !self.aspect_has_asme_standard(upper.target)
            || !self.aspect_has_asme_standard(lower.target)
        {
            return Err(format!(
                "a composite position frame requires a part declaration of {COMPOSITE_STANDARD}"
            ));
        }
        let features = self.features(upper.target, 0)?;
        self.position_axes(&features)?;
        if upper.material.is_some() || lower.material.is_some() {
            self.check_position_material(&features)?;
        }
        if lower.target != upper.target {
            let sort_groups = |mut groups: Vec<Feature<String>>| {
                for faces in &mut groups {
                    faces.sort_unstable();
                }
                groups.sort_unstable();
                groups
            };
            if sort_groups(self.features(lower.target, 0)?) != sort_groups(features.clone()) {
                return Err("the composite frame's segments control different features".into());
            }
        }
        let datum_sources = upper
            .datums
            .iter()
            .chain(&lower.datums)
            .map(|(_, source)| *source)
            .collect();
        let name = upper.name.clone();
        Ok(Found {
            order: id,
            datum_sources,
            name,
            kind: ItemKind::Position(PositionControl {
                features,
                frame: PositionFrame::Composite {
                    upper: self.position_segment(upper)?,
                    lower: self.position_segment(lower)?,
                },
            }),
        })
    }

    fn target_face_usage(&self, id: u64, owner: Option<u64>) -> Result<FaceUsage, String> {
        let links = self.sharing_at(id, "FEATURE_FOR_DATUM_TARGET_RELATIONSHIP", 3);
        let [(_, link)] = links.as_slice() else {
            return Err(if links.is_empty() {
                "it is tied to no face".into()
            } else {
                "it is tied to more than one face feature".into()
            });
        };
        let [Param::Str(_), Param::Str(_) | Param::Unset, aspect, placed] = *link else {
            return Err("its face relationship has invalid attributes".into());
        };
        if reference(Some(placed)) != Some(id) {
            return Err("its face relationship does not name one target".into());
        }
        let aspect = reference(Some(aspect)).ok_or("its face feature is missing")?;
        if owner.is_some() && self.aspect_params(aspect).and_then(|p| reference(p.get(2))) != owner
        {
            return Err("its face feature belongs to another part".into());
        }
        if self.definitional_flag(aspect) != Some("T") {
            return Err("its face feature needs .T. as its product definitional flag".into());
        }
        self.face_usage(aspect)?
            .ok_or_else(|| "its face feature names no face".into())
    }

    fn unlinked_datum_targets(&self) -> BTreeMap<u64, Vec<(u64, bool)>> {
        let mut datums = BTreeMap::<u64, Vec<u64>>::new();
        for (&id, entity) in self.g {
            if let Some(fields) = entity.part("DATUM")
                && let Some(owner) = reference(fields.get(2))
            {
                datums.entry(owner).or_default().push(id);
            }
        }
        let mut affected = BTreeMap::<u64, Vec<(u64, bool)>>::new();
        let targets: BTreeSet<_> = self
            .g
            .iter()
            .filter_map(|(&id, entity)| {
                if entity.part("PLACED_DATUM_TARGET_FEATURE").is_some() {
                    return Some(id);
                }
                reference(entity.part("FEATURE_FOR_DATUM_TARGET_RELATIONSHIP")?.get(3))
            })
            .collect();
        for id in targets {
            let fields = self
                .entity(id)
                .and_then(|entity| entity.part("PLACED_DATUM_TARGET_FEATURE"));
            let linked: Vec<_> = self
                .sharing_at(id, "SHAPE_ASPECT_RELATIONSHIP", 2)
                .into_iter()
                .filter_map(|(_, fields)| match fields {
                    [_, description, Param::Ref(target), Param::Ref(datum)]
                        if *target == id
                            && self.has(*datum, "DATUM")
                            && string(Some(description)).as_deref()
                                == Some(catallax_step::pmi::DATUM_TARGET) =>
                    {
                        Some(*datum)
                    }
                    _ => None,
                })
                .collect();
            let declared_owner = fields.and_then(|fields| reference(fields.get(2)));
            let face_usage = self.target_face_usage(id, None).ok();
            if let ([datum], Some(owner)) = (linked.as_slice(), declared_owner)
                && datums
                    .get(&owner)
                    .is_some_and(|datums| datums.contains(datum))
                && face_usage.as_ref().is_some_and(|usage| {
                    let [face] = usage.faces.as_slice() else {
                        return false;
                    };
                    usage.owner == owner
                        && self
                            .graphic_faces(*datum)
                            .is_ok_and(|faces| faces.contains(face))
                })
            {
                continue;
            }
            let mut owners = self.owner_shapes(id);
            for (_, relationship) in self.sharing_at(id, "FEATURE_FOR_DATUM_TARGET_RELATIONSHIP", 3)
            {
                owners.extend(
                    reference(relationship.get(2))
                        .and_then(|aspect| self.aspect_params(aspect))
                        .and_then(|fields| reference(fields.get(2)))
                        .filter(|owner| self.has(*owner, "PRODUCT_DEFINITION_SHAPE")),
                );
            }
            if let Some(owner) = fields
                .and_then(|fields| reference(fields.get(2)))
                .filter(|id| self.has(*id, "PRODUCT_DEFINITION_SHAPE"))
            {
                owners.insert(owner);
            }
            if let Some(usage) = &face_usage {
                owners = BTreeSet::from([usage.owner]);
            }
            for owner in owners {
                let candidates = datums.get(&owner).map_or(&[][..], Vec::as_slice);
                let possible: Vec<_> = candidates
                    .iter()
                    .copied()
                    .filter(|datum| {
                        let Some(usage) = &face_usage else {
                            return linked.is_empty() || linked.contains(datum);
                        };
                        self.graphic_faces(*datum).is_ok_and(|datum_faces| {
                            datum_faces.iter().any(|face| usage.faces.contains(face))
                        })
                    })
                    .collect();
                let ambiguous = possible.len() > 1;
                for datum in possible {
                    affected.entry(datum).or_default().push((id, ambiguous));
                }
            }
        }
        affected
    }

    /// The placed datum targets that set up a datum.
    fn placed_targets(&self, datum: u64) -> Result<Vec<u64>, String> {
        let owner = self
            .entity(datum)
            .and_then(|record| record.part("DATUM"))
            .and_then(|fields| reference(fields.get(2)));
        let targets = self
            .sharing
            .get(&datum)
            .into_iter()
            .flatten()
            .filter_map(|id| self.entity(*id)?.part("SHAPE_ASPECT_RELATIONSHIP"))
            .filter_map(|fields| {
                let from = fields.get(2);
                let declared =
                    string(fields.get(1)).as_deref() == Some(catallax_step::pmi::DATUM_TARGET);
                let placed = fields.iter().any(|field| {
                    references(Some(field))
                        .into_iter()
                        .any(|id| self.has(id, "PLACED_DATUM_TARGET_FEATURE"))
                });
                if reference(fields.get(3)) == Some(datum)
                    && let Some(target) = reference(from)
                    && let Ok(usage) = self.target_face_usage(target, None)
                    && Some(usage.owner) != owner
                {
                    return None;
                }
                (declared || placed).then(|| {
                    if !declared || fields.len() != 4 || reference(fields.get(3)) != Some(datum) {
                        return Err("its datum target relationship is unreadable".into());
                    }
                    reference(from)
                        .ok_or_else(|| "its datum target relationship has no target".into())
                })
            })
            .collect::<Result<Vec<_>, String>>()?;
        if let Some(&(target, ambiguous)) = self
            .orphaned_targets
            .get_or_init(|| self.unlinked_datum_targets())
            .get(&datum)
            .and_then(|targets| targets.first())
        {
            let reason = if ambiguous {
                "its datum ownership is ambiguous"
            } else {
                "its datum relationship is missing or unreadable"
            };
            return Err(format!("its datum target #{target} was not read: {reason}"));
        }
        Ok(targets)
    }

    /// An `AXIS2_PLACEMENT_3D` as the file writes it.
    fn placement(&self, id: u64) -> Option<Placement> {
        let [Param::Str(name), origin, axis, reference_dir] =
            self.entity(id)?.part("AXIS2_PLACEMENT_3D")?
        else {
            return None;
        };
        let direction = |param: &Param| -> Option<Option<[Rational; 3]>> {
            match param {
                Param::Unset => Some(None),
                param => {
                    let [Param::Str(_), ratios] =
                        self.entity(reference(Some(param))?)?.part("DIRECTION")?
                    else {
                        return None;
                    };
                    let found = coordinates(Some(ratios))?;
                    (!is_zero3(&found)).then_some(Some(found))
                }
            }
        };
        let axis =
            direction(axis)?.unwrap_or([Rational::zero(), Rational::zero(), Rational::one()]);
        // A surface is the same whichever way round it is placed. An annotation
        // is not, so a written direction that says nothing is no reading.
        let written = direction(reference_dir)?;
        if written
            .as_ref()
            .is_some_and(|written| !leaves(&axis, written))
        {
            return None;
        }
        let reference_dir = placement_reference(&axis, written)?;
        Some(Placement {
            name: decode(name).unwrap_or_default(),
            origin: self.point_coordinates(reference(Some(origin))?)?,
            axis,
            reference: reference_dir,
        })
    }

    fn planar_placement(&self, surface: u64) -> Option<Placement> {
        let plane = self.entity(surface)?.part("PLANE")?;
        self.placement(reference(plane.get(1))?)
    }

    fn planar_trim_sign(&self, face: u64, frame: &Placement) -> Option<bool> {
        let mut area = Rational::zero();
        let bits = 128;
        let ball = |value: &Rational| Ball::from_rational(value, bits);
        let mut sectors = None;
        for edge in self.face_trim(face)? {
            let [a, b] = edge.vertices;
            let [start, end] = if edge.forward { [a, b] } else { [b, a] };
            let start_at = self.vertex_coordinates(start)?;
            let end_at = self.vertex_coordinates(end)?;
            let start_offset = sub3(&start_at, &frame.origin);
            let end_offset = sub3(&end_at, &frame.origin);
            if !dot3(&start_offset, &frame.axis).is_zero()
                || !dot3(&end_offset, &frame.axis).is_zero()
            {
                return None;
            }
            let curve = self.trim_curve(edge.curve)?;
            if curve.part("LINE").is_some() {
                area = area + dot3(&cross3(&start_offset, &end_offset), &frame.axis);
                continue;
            }
            let [_, placement, radius] = curve.part("CIRCLE")? else {
                return None;
            };
            let circle = self.placement(reference(Some(placement))?)?;
            let radius = number(Some(radius)).filter(|radius| *radius > Rational::zero())?;
            let radius_sq = &radius * &radius;
            let centre = sub3(&circle.origin, &frame.origin);
            if !is_zero3(&cross3(&circle.axis, &frame.axis))
                || !dot3(&centre, &frame.axis).is_zero()
            {
                return None;
            }
            let along_circle = edge.forward == edge.same_sense;
            let mut radial = [
                sub3(&start_at, &circle.origin),
                sub3(&end_at, &circle.origin),
            ];
            if radial.iter().any(|v| dot3(v, v) != radius_sq) {
                return None;
            }
            if !along_circle {
                radial.swap(0, 1);
            }
            let sweep = if start == end {
                Ball::pi(bits) * ball(&Rational::from_i64(2))
            } else {
                let y = dot3(&cross3(&radial[0], &radial[1]), &circle.axis);
                let x = dot3(&radial[0], &radial[1]);
                if y.is_zero() {
                    if x >= Rational::zero() {
                        return None;
                    }
                    Ball::pi(bits)
                } else {
                    let axis_length = ball(&dot3(&circle.axis, &circle.axis)).sqrt()?;
                    let mut angle = Ball::atan2(&ball(&y), &(ball(&x) * axis_length))?;
                    if y < Rational::zero() {
                        angle = angle + Ball::pi(bits) * ball(&Rational::from_i64(2));
                    }
                    angle
                }
            };
            let sector = ball(&radius_sq) * sweep;
            let sector = if along_circle == (dot3(&circle.axis, &frame.axis) > Rational::zero()) {
                sector
            } else {
                -sector
            };
            sectors = Some(match sectors {
                Some(sum) => sum + sector,
                None => sector,
            });
            area = area + dot3(&cross3(&centre, &sub3(&end_at, &start_at)), &frame.axis);
        }
        if let Some(sectors) = sectors {
            let axis_length = ball(&dot3(&frame.axis, &frame.axis)).sqrt()?;
            return (ball(&area) + sectors * axis_length)
                .sign()
                .map(|sign| sign == StrictSign::Positive);
        }
        (!area.is_zero()).then(|| area > Rational::zero())
    }

    fn effective_face_sense(&self, id: u64, mut same: bool) -> Option<bool> {
        let shells = self.sharing_at(id, "CLOSED_SHELL", 1);
        if shells.len() > 1 {
            return None;
        }
        if let [(shell, _)] = shells.as_slice() {
            let oriented = self.sharing_at(*shell, "ORIENTED_CLOSED_SHELL", 2);
            match oriented.as_slice() {
                [] => {}
                [(_, [_, Param::Derived, _, Param::Enum(flag)])] if flag == "T" => {}
                [(_, [_, Param::Derived, _, Param::Enum(flag)])] if flag == "F" => same = !same,
                _ => return None,
            }
        }
        Some(same)
    }

    /// The plane of a planar face and its normal pointing out of the material.
    fn outward_plane(&self, face: &str) -> Option<([Rational; 3], [Rational; 3])> {
        let id: u64 = face.strip_prefix('#')?.parse().ok()?;
        let params = self.entity(id)?.part("ADVANCED_FACE")?;
        let placement = self.planar_placement(reference(params.get(2))?)?;
        let same = boolean(params.get(3)?)?;
        if self.planar_trim_sign(id, &placement)? != same {
            return None;
        }
        let normal = if self.effective_face_sense(id, same)? {
            placement.axis
        } else {
            neg3(&placement.axis)
        };
        Some((placement.origin, normal))
    }

    fn vertex_coordinates(&self, vertex: u64) -> Option<Vec3> {
        let [Param::Str(_), Param::Ref(point)] = self.entity(vertex)?.part("VERTEX_POINT")? else {
            return None;
        };
        self.point_coordinates(*point)
    }

    fn face_trim(&self, face: u64) -> Option<Vec<TrimEdge>> {
        let [Param::Str(_), bounds, Param::Ref(surface), sense] =
            self.entity(face)?.part("ADVANCED_FACE")?
        else {
            return None;
        };
        boolean(sense)?;
        let surface = self.entity(*surface)?.type_name();
        let mut trim = Vec::new();
        let mut outer = false;
        let mut oriented_uses = BTreeSet::new();
        for bound in reference_list(Some(bounds))? {
            let entity = self.entity(bound)?;
            if !matches!(entity.type_name(), "FACE_BOUND" | "FACE_OUTER_BOUND")
                || (entity.type_name() == "FACE_OUTER_BOUND" && std::mem::replace(&mut outer, true))
            {
                return None;
            }
            let [Param::Str(_), Param::Ref(cycle), sense] = entity.part(entity.type_name())? else {
                return None;
            };
            let bound_forward = boolean(sense)?;
            let cycle = self.entity(*cycle)?;
            if let Some([Param::Str(_), Param::Ref(vertex)]) = cycle.part("VERTEX_LOOP")
                && matches!(
                    surface,
                    "SPHERICAL_SURFACE" | "TOROIDAL_SURFACE" | "CONICAL_SURFACE"
                )
            {
                self.vertex_coordinates(*vertex)?;
                continue;
            }
            let [Param::Str(_), members] = cycle.part("EDGE_LOOP")? else {
                return None;
            };
            let mut first = None;
            let mut previous = None;
            for use_id in reference_list(Some(members))? {
                if !oriented_uses.insert(use_id) {
                    return None;
                }
                let [
                    Param::Str(_),
                    Param::Derived,
                    Param::Derived,
                    Param::Ref(edge),
                    sense,
                ] = self.entity(use_id)?.part("ORIENTED_EDGE")?
                else {
                    return None;
                };
                let forward = boolean(sense)?;
                let [
                    Param::Str(_),
                    Param::Ref(a),
                    Param::Ref(b),
                    Param::Ref(curve),
                    sense,
                ] = self.entity(*edge)?.part("EDGE_CURVE")?
                else {
                    return None;
                };
                self.vertex_coordinates(*a)?;
                self.vertex_coordinates(*b)?;
                self.trim_curve(*curve)?;
                let [start, end] = if forward { [*a, *b] } else { [*b, *a] };
                if previous.is_some_and(|other| other != start) {
                    return None;
                }
                first.get_or_insert(start);
                previous = Some(end);
                trim.push(TrimEdge {
                    id: *edge,
                    vertices: [*a, *b],
                    curve: *curve,
                    forward: forward == bound_forward,
                    same_sense: boolean(sense)?,
                });
            }
            if first != previous {
                return None;
            }
        }
        Some(trim)
    }

    /// Millimetres in the length unit of a representation context.
    fn context_millimetres(&self, context: u64) -> Result<Rational, String> {
        let units = self
            .entity(context)
            .and_then(|entity| entity.part("GLOBAL_UNIT_ASSIGNED_CONTEXT"))
            .and_then(|fields| reference_list(fields.first()))
            .ok_or("the context has no known length unit")?;
        let mut scale = None;
        for unit in units {
            let entity = self
                .entity(unit)
                .ok_or("the context refers to a missing unit")?;
            if entity.part("LENGTH_UNIT").is_none() {
                continue;
            }
            let length = unit_millimetres(self.g, unit, 0)
                .map_err(|_| "the context has an unreadable length unit")?;
            if scale.as_ref().is_some_and(|known| known != &length) {
                return Err("the context has conflicting length units".into());
            }
            scale = Some(length);
        }
        scale.ok_or_else(|| "the context has no known length unit".into())
    }

    fn representation_scale(&self, representation: u64) -> Result<Rational, String> {
        let context = self
            .entity(representation)
            .and_then(|entity| {
                entity
                    .part("REPRESENTATION")
                    .or_else(|| (entity.parts.len() == 1).then(|| entity.parts[0].1.as_slice()))
            })
            .and_then(|fields| reference(fields.get(2)))
            .ok_or("the representation has no unit context")?;
        self.context_millimetres(context)
    }

    fn presentation_scale(&self, model: u64) -> Result<Rational, String> {
        let scale = self.representation_scale(model)?;
        let members = self
            .entity(model)
            .and_then(Self::draughting_model)
            .and_then(|fields| reference_list(fields.get(1)))
            .ok_or("the draughting model has unreadable members")?;
        let maps: BTreeSet<_> = members
            .iter()
            .copied()
            .filter(|&id| self.has(id, "MAPPED_ITEM"))
            .collect();
        if members.iter().any(|&id| {
            self.entity(id)
                .and_then(|item| item.part("STYLED_ITEM"))
                .and_then(|fields| reference(fields.get(2)))
                .is_some_and(|mapped| self.has(mapped, "MAPPED_ITEM") && !maps.contains(&mapped))
        }) {
            return Err("a styled map without a direct mapped item member is not supported".into());
        }
        let mapped = match maps.len() {
            0 => return Ok(scale),
            1 => *maps.first().expect("one mapped item"),
            _ => return Err("the draughting model has ambiguous geometry mappings".into()),
        };
        let frames = (|| {
            let [Param::Str(_), source, target] = self.entity(mapped)?.part("MAPPED_ITEM")? else {
                return None;
            };
            let [origin, geometry] = self
                .entity(reference(Some(source))?)?
                .part("REPRESENTATION_MAP")?
            else {
                return None;
            };
            let geometry = reference(Some(geometry))?;
            if self.entity(geometry)?.type_name() != "ADVANCED_BREP_SHAPE_REPRESENTATION"
                || self.representation_scale(geometry).ok()? != scale
            {
                return None;
            }
            Some((
                self.placement(reference(Some(origin))?)?,
                self.placement(reference(Some(target))?)?,
            ))
        })();
        let (source, target) =
            frames.ok_or("the draughting model has an unreadable geometry mapping")?;
        let same_direction = |a, b| is_zero3(&cross3(a, b)) && dot3(a, b) > Rational::zero();
        if source.origin != target.origin
            || !same_direction(&source.axis, &target.axis)
            || !same_direction(&source.reference, &target.reference)
        {
            return Err("the draughting model has a nonidentity geometry mapping".into());
        }
        Ok(scale)
    }

    fn trim_curve(&self, id: u64) -> Option<&'a Entity> {
        let mut curve = self.entity(id)?;
        for wrapper in ["SURFACE_CURVE", "SEAM_CURVE"] {
            if let Some(params) = curve.part(wrapper) {
                curve = self.entity(reference(params.get(1))?)?;
            }
        }
        Some(curve)
    }

    /// The complete trim of a planar face from the file's own edge records,
    /// in millimetres, or `None` when an edge is not a line or a circle.
    fn face_boundary(&self, face: &str, scale: &Rational) -> Option<PlanarBoundary> {
        self.face_boundary_in_units(face, scale, scale)
    }

    fn face_boundary_in_units(
        &self,
        face: &str,
        scale: &Rational,
        mm_per_unit: &Rational,
    ) -> Option<PlanarBoundary> {
        let id: u64 = face.strip_prefix('#')?.parse().ok()?;
        let params = self.entity(id)?.part("ADVANCED_FACE")?;
        let plane = self.entity(reference(params.get(2))?)?.part("PLANE")?;
        let frame = self.placement(reference(plane.get(1))?)?;
        let at = |p: &[Rational; 3]| {
            Point3::new(
                Real::from_rational(&p[0] * scale),
                Real::from_rational(&p[1] * scale),
                Real::from_rational(&p[2] * scale),
            )
        };
        let along = |v: &[Rational; 3]| {
            Vector3::new(
                Real::from_rational(v[0].clone()),
                Real::from_rational(v[1].clone()),
                Real::from_rational(v[2].clone()),
            )
        };
        let mut vertices = Vec::new();
        let mut indices = BTreeMap::new();
        let mut edges = Vec::new();
        let in_plane =
            |point: &[Rational; 3]| dot3(&sub3(point, &frame.origin), &frame.axis).is_zero();
        for edge in self.face_trim(id)? {
            let mut ends = [0usize; 2];
            let mut points = Vec::with_capacity(2);
            for (slot, vertex) in ends.iter_mut().zip(edge.vertices) {
                let point = self.vertex_coordinates(vertex)?;
                if !in_plane(&point) {
                    return None;
                }
                *slot = *indices.entry(vertex).or_insert_with(|| {
                    vertices.push(at(&point));
                    vertices.len() - 1
                });
                points.push(point);
            }
            let same_sense = edge.same_sense;
            let curve = self.trim_curve(edge.curve)?;
            if let Some([Param::Str(_), point, vector]) = curve.part("LINE") {
                let origin = self.point_coordinates(reference(Some(point))?)?;
                let [Param::Str(_), direction, magnitude] =
                    self.entity(reference(Some(vector))?)?.part("VECTOR")?
                else {
                    return None;
                };
                let [Param::Str(_), ratios] = self
                    .entity(reference(Some(direction))?)?
                    .part("DIRECTION")?
                else {
                    return None;
                };
                let direction = coordinates(Some(ratios))?;
                let [x, y, z] = direction;
                let direction = RVector3::new(x, y, z);
                let [x, y, z] = origin;
                let origin = RPoint3::new(x, y, z);
                let endpoint = |index: usize| {
                    let [x, y, z] = points[index].clone();
                    RPoint3::new(x, y, z)
                };
                let ordered = if same_sense { [0, 1] } else { [1, 0] };
                if number(Some(magnitude))? <= Rational::zero()
                    || !catallax_step::pmi::line_matches_trim(
                        [&endpoint(ordered[0]), &endpoint(ordered[1])],
                        &origin,
                        &direction,
                        mm_per_unit,
                    )
                {
                    return None;
                }
                edges.push(PlanarEdge::Segment(ends));
            } else {
                let [Param::Str(_), placement, radius] = curve.part("CIRCLE")? else {
                    return None;
                };
                let placement = self.placement(reference(Some(placement))?)?;
                let radius = number(Some(radius))?;
                if radius <= Rational::zero()
                    || !in_plane(&placement.origin)
                    || !is_zero3(&cross3(&placement.axis, &frame.axis))
                    || points.iter().any(|point| {
                        let offset = sub3(point, &placement.origin);
                        dot3(&offset, &offset) != &radius * &radius
                    })
                    || (ends[0] != ends[1] && points[0] == points[1])
                {
                    return None;
                }
                let radius = &radius * scale;
                edges.push(PlanarEdge::Arc {
                    circle: Circle {
                        center: at(&placement.origin),
                        normal: along(&placement.axis),
                        radius_sq: Real::from_rational(&radius * &radius),
                        ref_dir: along(&placement.reference),
                    },
                    ends: (ends[0] != ends[1])
                        .then(|| if same_sense { ends } else { [ends[1], ends[0]] }),
                });
            }
        }
        (!edges.is_empty()).then(|| PlanarBoundary {
            plane: Plane {
                origin: at(&frame.origin),
                normal: along(&frame.axis),
                ref_dir: along(&frame.reference),
            },
            vertices,
            edges,
        })
    }

    /// The equivalent Unicode string a callout's validation property states.
    fn callout_text(&self, callout: u64, model: u64) -> Result<Option<String>, String> {
        for (within, fields) in
            self.sharing_at(callout, "CHARACTERIZED_ITEM_WITHIN_REPRESENTATION", 2)
        {
            if reference(fields.get(3)) != Some(model) {
                continue;
            }
            for (property, _) in self.sharing_at(within, "PROPERTY_DEFINITION", 2) {
                for (_, link) in self.sharing_at(property, "PROPERTY_DEFINITION_REPRESENTATION", 0)
                {
                    let Some(representation) =
                        reference(link.get(1)).and_then(|id| self.entity(id))
                    else {
                        continue;
                    };
                    for item in references(representation.parts[0].1.get(1)) {
                        if let Some(fields) = self
                            .entity(item)
                            .and_then(|entity| entity.part("DESCRIPTIVE_REPRESENTATION_ITEM"))
                            && string(fields.first()).as_deref()
                                == Some("equivalent unicode string")
                        {
                            return string(fields.get(1)).map(Some).ok_or_else(|| "the callout equivalent text has an unsupported STEP encoding or is missing".into());
                        }
                    }
                }
            }
        }
        Ok(None)
    }

    fn point_coordinates(&self, id: u64) -> Option<[Rational; 3]> {
        let [Param::Str(_), point] = self.entity(id)?.part("CARTESIAN_POINT")? else {
            return None;
        };
        coordinates(Some(point))
    }

    fn graphic_geometry(&self, occurrences: &[u64]) -> Result<(String, Vec<Vec<Vec3>>), String> {
        let mut kind = String::new();
        let mut strokes = Vec::new();
        for id in occurrences {
            let occurrence = self
                .entity(*id)
                .ok_or("an annotation occurrence is missing")?;
            if occurrence.type_name() != "ANNOTATION_CURVE_OCCURRENCE"
                || occurrence.parts.len() != 1
            {
                return Err(format!(
                    "a {} has no supported strokes",
                    occurrence.type_name()
                ));
            }
            let fields = occurrence.parts[0].1.as_slice();
            let [Param::Str(_), styles, geometry] = fields else {
                return Err("an annotation occurrence has invalid attributes".into());
            };
            reference_list(Some(styles)).ok_or("an annotation occurrence has unreadable styles")?;
            let item = reference(Some(geometry))
                .and_then(|id| self.entity(id))
                .ok_or("an annotation occurrence has no geometry")?;
            let set = item
                .part("GEOMETRIC_CURVE_SET")
                .ok_or_else(|| format!("a {} has no supported strokes", item.type_name()))?;
            let [Param::Str(_), members] = set else {
                return Err("an annotation curve set has invalid attributes".into());
            };
            if kind.is_empty() {
                kind = string(set.first()).unwrap_or_default();
            }
            for id in reference_list(Some(members))
                .ok_or("an annotation curve set has unreadable members")?
            {
                let curve = self.entity(id).ok_or("an annotation curve is missing")?;
                let polyline = curve.part("POLYLINE").ok_or_else(|| {
                    format!(
                        "an annotation curve is a {}, which is not read",
                        curve.type_name()
                    )
                })?;
                let [Param::Str(_), points] = polyline else {
                    return Err("an annotation polyline has invalid attributes".into());
                };
                let points = reference_sequence(Some(points))
                    .ok_or("an annotation polyline has an unreadable point list")?
                    .into_iter()
                    .map(|id| {
                        self.point_coordinates(id)
                            .ok_or("an annotation polyline has an unreadable point")
                    })
                    .collect::<Result<Vec<_>, _>>()?;
                if points.len() < 2 {
                    return Err("an annotation polyline needs at least two points".into());
                }
                if points.windows(2).all(|pair| pair[0] == pair[1]) {
                    return Err("an annotation polyline has coincident points".into());
                }
                strokes.push(points);
            }
        }
        if strokes.is_empty() {
            return Err("the callout has no supported strokes".into());
        }
        Ok((kind, strokes))
    }

    fn annotation_plane(&self, id: u64) -> Option<GraphicPlane> {
        let [Param::Str(_), styles, carrier, _] = self.entity(id)?.part("ANNOTATION_PLANE")? else {
            return None;
        };
        reference_list(Some(styles))?;
        let [Param::Str(_), frame] = self.entity(reference(Some(carrier))?)?.part("PLANE")? else {
            return None;
        };
        let frame = self.placement(reference(Some(frame))?)?;
        Some(GraphicPlane {
            origin_mm: frame.origin,
            normal: frame.axis,
            reference: frame.reference,
        })
    }

    /// A saved view's camera (recommended practices, section 9.4.2.6), with
    /// lengths in millimetres.
    fn camera(&self, id: u64, scale: &Rational) -> Result<Camera, String> {
        let entity = self.entity(id).ok_or("the camera is missing")?;
        if entity.parts.len() != 1 || entity.type_name() != "CAMERA_MODEL_D3" {
            return Err(format!("a {} is not read", entity.type_name()));
        }
        let params = entity.parts[0].1.as_slice();
        let frame = reference(params.get(1))
            .and_then(|frame| self.placement(frame))
            .ok_or("the camera has no readable placement or its placement axes are parallel")?;
        let norm = dot3(&frame.axis, &frame.axis);
        let up = cross3(&frame.axis, &frame.reference).map(|value| &value / &norm);
        let volume = reference(params.get(2))
            .and_then(|volume| self.entity(volume))
            .and_then(|volume| volume.part("VIEW_VOLUME"))
            .ok_or("the camera has no view volume")?;
        let perspective = match volume.first() {
            Some(Param::Enum(kind)) if kind == "CENTRAL" => true,
            Some(Param::Enum(kind)) if kind == "PARALLEL" => false,
            _ => return Err("the camera's projection is neither central nor parallel".into()),
        };
        let projection = reference(volume.get(1))
            .and_then(|id| self.point_coordinates(id))
            .ok_or("the camera has no projection point")?;
        if !is_zero3(&projection) {
            return Err("the camera's projection point is outside the placement origin".into());
        }
        if [4, 6, 7]
            .iter()
            .any(|&index| !matches!(volume.get(index), Some(Param::Enum(flag)) if flag == "F"))
        {
            return Err("the camera has active or unreadable clipping".into());
        }
        let distance = number(volume.get(2))
            .filter(|value| *value > Rational::zero())
            .ok_or("the camera needs a positive view distance")?;
        let window = reference(volume.get(8))
            .and_then(|window| self.entity(window))
            .and_then(|window| window.part("PLANAR_BOX"))
            .ok_or("the camera has no view window")?;
        let size = |index: usize| {
            number(window.get(index))
                .filter(|value| *value > Rational::zero())
                .ok_or("the camera's window needs a positive size")
        };
        let dimensions = [size(1)?, size(2)?];
        let placement = reference(window.get(3))
            .and_then(|id| self.placement(id))
            .ok_or("the camera's window has no 3D placement")?;
        let negative_half = Rational::from_ratio(-1, 2).expect("a nonzero denominator");
        if placement.origin[0] != &dimensions[0] * &negative_half
            || placement.origin[1] != &dimensions[1] * &negative_half
        {
            return Err("the camera's window is off centre".into());
        }
        if placement.origin[2] != distance {
            return Err("the camera's window depth differs from its view distance".into());
        }
        let across = placement.reference;
        if !placement.axis[0].is_zero()
            || !placement.axis[1].is_zero()
            || placement.axis[2] <= Rational::zero()
            || across[0] <= Rational::zero()
            || !across[1].is_zero()
            || !across[2].is_zero()
        {
            return Err("the camera's window is rotated".into());
        }
        Ok(Camera {
            eye: frame.origin.map(|value| &value * scale),
            direction: frame.axis,
            up,
            distance: &distance * scale,
            window: dimensions.map(|value| &value * scale),
            perspective,
        })
    }

    fn graphic_callout(entity: &Entity) -> Option<&str> {
        const CALLOUTS: &[&str] = &[
            "ANGULAR_DIMENSION",
            "CURVE_DIMENSION",
            "DATUM_FEATURE_CALLOUT",
            "DATUM_TARGET_CALLOUT",
            "DIAMETER_DIMENSION",
            "DIMENSION_CALLOUT",
            "DIMENSION_CURVE_DIRECTED_CALLOUT",
            "DRAUGHTING_CALLOUT",
            "DRAUGHTING_ELEMENTS",
            "GEOMETRICAL_TOLERANCE_CALLOUT",
            "LEADER_DIRECTED_CALLOUT",
            "LEADER_DIRECTED_DIMENSION",
            "LINEAR_DIMENSION",
            "ORDINATE_DIMENSION",
            "PROJECTION_DIRECTED_CALLOUT",
            "RADIUS_DIMENSION",
            "STRUCTURED_DIMENSION_CALLOUT",
            "SURFACE_CONDITION_CALLOUT",
        ];
        entity
            .parts
            .iter()
            .rev()
            .find_map(|(kind, _)| CALLOUTS.contains(&kind.as_str()).then_some(kind.as_str()))
    }

    /// The fields of a draughting model written as one simple record. The
    /// complex form is not read.
    fn draughting_model(entity: &Entity) -> Option<&[Param]> {
        let fields = entity
            .part("DRAUGHTING_MODEL")
            .filter(|_| entity.parts.len() == 1)?;
        matches!(fields, [Param::Str(_), Param::List(_), Param::Ref(_)]).then_some(fields)
    }

    fn draughting_models_containing(&self, member: u64) -> impl Iterator<Item = u64> + '_ {
        self.draughting_membership
            .get(&member)
            .into_iter()
            .flatten()
            .copied()
            .inspect(move |_| {
                #[cfg(test)]
                if self.has(member, "ANNOTATION_PLANE") {
                    count_plane_lookup();
                }
            })
    }

    fn graphic_faces(&self, id: u64) -> Result<Vec<String>, String> {
        self.attached_faces(id)?
            .ok_or_else(|| "its linked item names no face feature".into())
    }

    fn attached_faces(&self, id: u64) -> Result<Option<Vec<String>>, String> {
        let entity = self.entity(id).ok_or("its linked item is missing")?;
        let mut aspects = Vec::new();
        if let Some(fields) = entity.part("DIMENSIONAL_SIZE") {
            aspects.extend(reference(fields.first()));
        } else if let Some((_, a, b)) = self.relationship(id)
            && (entity.part("DIMENSIONAL_LOCATION").is_some()
                || entity.part("ANGULAR_LOCATION").is_some())
        {
            aspects.extend([a, b]);
        } else if let Some(fields) = entity.part("PROPERTY_DEFINITION") {
            aspects.extend(reference(fields.get(2)));
        } else if entity.type_name() == "DATUM" {
            aspects.extend(self.datum_features(id)?);
        } else if let Some(fields) = entity.part("GEOMETRIC_TOLERANCE").or_else(|| {
            Characteristic::of_entity(entity.type_name()).map(|_| entity.parts[0].1.as_slice())
        }) {
            let target = reference(fields.get(3)).ok_or("its linked tolerance names no feature")?;
            aspects.push(
                self.entity(target)
                    .and_then(|item| item.part("DIMENSIONAL_SIZE"))
                    .and_then(|fields| reference(fields.first()))
                    .unwrap_or(target),
            );
        } else if let Some(fields) = entity.part("PLACED_DATUM_TARGET_FEATURE") {
            let owner = reference(fields.get(2)).ok_or("its target has no owning part")?;
            return self
                .target_face_usage(id, Some(owner))
                .map(|usage| Some(usage.faces));
        } else if self.aspect_params(id).is_some() {
            aspects.push(id);
        } else {
            return Ok(None);
        }
        if aspects.is_empty() {
            return Err("its linked item names no face feature".into());
        }
        let mut faces = Vec::new();
        for aspect in aspects {
            faces.extend(self.features(aspect, 0)?.into_iter().flatten());
        }
        Ok(Some(faces))
    }

    /// The read finishes of each owning shape by name, each with the aspect
    /// it is on, for callouts that name their finish instead of linking it.
    fn finishes<'b>(&self, items: &'b [(u64, Item<String>)]) -> Finishes<'b> {
        let mut finishes = Finishes::new();
        for (property, item) in items {
            if matches!(item.kind, ItemKind::Texture(_))
                && let Some(name) = self.id_attribute(*property)
                && let Some(aspect) = self
                    .entity(*property)
                    .and_then(|e| e.part("PROPERTY_DEFINITION"))
                    .and_then(|fields| reference(fields.get(2)))
                && let Some(owner) = self
                    .aspect_params(aspect)
                    .and_then(|fields| reference(fields.get(2)))
            {
                finishes
                    .entry(owner)
                    .or_default()
                    .entry(name)
                    .or_default()
                    .push((aspect, item));
            }
        }
        finishes
    }

    fn legacy_texture<'b>(
        &self,
        name: &str,
        text: Option<&str>,
        aspect: u64,
        finishes: &Finishes<'b>,
    ) -> Result<Option<&'b str>, String> {
        let Some([Param::Str(aspect_name), _, owner, Param::Enum(flag)]) = self
            .entity(aspect)
            .filter(|entity| entity.parts.len() == 1)
            .and_then(|entity| entity.part("SHAPE_ASPECT"))
        else {
            return Ok(None);
        };
        let Some(owner) =
            reference(Some(owner)).filter(|id| self.has(*id, "PRODUCT_DEFINITION_SHAPE"))
        else {
            return Ok(None);
        };
        if flag != "T" || decode(aspect_name).as_deref() != Some(name) {
            return Ok(None);
        }
        let Some((prefix, requirement)) = text.and_then(|text| text.split_once(r"\w\w\w\w")) else {
            return Ok(None);
        };
        let process = match prefix {
            "SRFAPAN" => Process::Any,
            "SRFMRRN" => Process::Removal,
            "SRFNMRN" => Process::NoRemoval,
            _ => return Ok(None),
        };
        let Some((parameter, value)) = requirement.split_once(' ') else {
            return Ok(None);
        };
        let Ok(value) = Rational::parse(value) else {
            return Ok(None);
        };
        let Some(mut faces) = self.used_faces(aspect)? else {
            return Ok(None);
        };
        faces.sort();
        let named = finishes
            .get(&owner)
            .and_then(|named| named.get(name))
            .map_or(&[][..], Vec::as_slice);
        let mut matched = named.iter().copied().filter(|(semantic_aspect, item)| {
            #[cfg(test)]
            count_finish_probe();
            let ItemKind::Texture(texture) = &item.kind else {
                return false;
            };
            *semantic_aspect != aspect
                && texture.parameter == parameter
                && texture.value == value
                && texture.process == process
                && texture
                    .feature
                    .iter()
                    .cloned()
                    .collect::<BTreeSet<_>>()
                    .into_iter()
                    .eq(faces.iter().cloned())
        });
        let first = matched.next();
        if matched.next().is_some() {
            return Err("its legacy surface texture association matches several finishes".into());
        }
        Ok(first.map(|(_, item)| item.id.as_str()))
    }

    /// Resolves saved-view membership and groups retained drawings by their
    /// metadata so views can share the same graphic when its details agree.
    fn presentation(
        &self,
        items: &[(u64, Item<String>)],
        lowers: &BTreeMap<u64, u64>,
        skipped: &mut Vec<SkippedPmi>,
    ) -> (Vec<SavedView>, Vec<GraphicCallout>) {
        let mut by_entity: BTreeMap<u64, &str> = items
            .iter()
            .map(|(entity, item)| (*entity, item.id.as_str()))
            .collect();
        let finishes = std::cell::OnceCell::new();
        for (datum, item) in items {
            if matches!(item.kind, ItemKind::Datum(_)) {
                for feature in self.datum_features(*datum).expect("the datum was read") {
                    by_entity.insert(feature, item.id.as_str());
                }
            }
        }
        for (lower, upper) in lowers {
            if let Some(name) = by_entity.get(upper).copied() {
                by_entity.insert(*lower, name);
            }
        }
        let contexts: BTreeMap<_, _> = self
            .g
            .iter()
            .filter_map(|(&model, entity)| {
                let fields = Self::draughting_model(entity)?;
                let cameras: Vec<_> = references(fields.get(1))
                    .into_iter()
                    .filter(|id| {
                        self.entity(*id)
                            .is_some_and(|entity| entity.type_name().starts_with("CAMERA_MODEL"))
                    })
                    .collect();
                let scale = self.presentation_scale(model);
                let usable = cameras.is_empty()
                    || scale.as_ref().is_ok_and(|scale| {
                        cameras.iter().any(|id| self.camera(*id, scale).is_ok())
                    });
                Some((model, (!cameras.is_empty(), usable, scale)))
            })
            .collect();
        let global_models: BTreeMap<_, BTreeSet<_>> = contexts
            .iter()
            .filter(|(_, (view, _, _))| *view)
            .map(|(&model, _)| {
                let globals = self
                    .sharing_at(model, "MECHANICAL_DESIGN_AND_DRAUGHTING_RELATIONSHIP", 2)
                    .into_iter()
                    .filter_map(|(_, fields)| match fields {
                        [_, _, Param::Ref(view), Param::Ref(global)] if *view == model => {
                            Some(*global)
                        }
                        _ => None,
                    })
                    .filter(|global| contexts.get(global).is_some_and(|(view, _, _)| !view))
                    .collect();
                (model, globals)
            })
            .collect();
        let mut presented = BTreeMap::new();
        let mut graphics = BTreeMap::new();
        let mut drawings = BTreeMap::new();
        let mut callout_scales = BTreeMap::new();
        for (&callout, entity) in self.g {
            if let Some(members) = Self::draughting_model(entity)
                .and_then(|model| reference_list(model.get(1)))
                .or_else(|| {
                    entity
                        .part("ANNOTATION_PLANE")
                        .and_then(|plane| reference_list(plane.get(3)))
                })
            {
                for member in members {
                    if self.entity(member).is_some_and(|member| {
                        member.parts.iter().any(|(kind, _)| {
                            kind.contains("ANNOTATION") && kind.ends_with("_OCCURRENCE")
                        })
                    }) {
                        skipped.push(SkippedPmi {
                            entity: format!("#{callout}"),
                            kind: entity.type_name().into(),
                            reason: format!(
                                "annotation occurrence #{member} as a presentation member is not supported"
                            ),
                        });
                    }
                }
            }
            let Some(kind) = Self::graphic_callout(entity) else {
                continue;
            };
            let params = &entity.parts[0].1;
            if kind != "DRAUGHTING_CALLOUT"
                || entity.parts.len() != 1
                || !matches!(params.as_slice(), [Param::Str(_), Param::List(_)])
            {
                skipped.push(SkippedPmi {
                    entity: format!("#{callout}"),
                    kind: kind.into(),
                    reason: "this draughting callout form is not supported".into(),
                });
                continue;
            }
            let name = string(params.first()).unwrap_or_default();
            let Some(occurrences) = reference_list(params.get(1)) else {
                skipped.push(SkippedPmi {
                    entity: format!("#{callout}"),
                    kind: kind.into(),
                    reason: "the callout has unreadable annotation occurrences".into(),
                });
                continue;
            };
            let subjects: Vec<_> = std::iter::once(callout)
                .chain(occurrences.iter().copied())
                .collect();
            let mut associations = BTreeMap::<_, Vec<_>>::new();
            let mut associated = BTreeSet::new();
            for &subject in &subjects {
                for (_, association) in
                    self.sharing_at(subject, "DRAUGHTING_MODEL_ITEM_ASSOCIATION", 4)
                {
                    if let Some(model) = reference(association.get(3)) {
                        associated.insert(model);
                        associations.entry(model).or_default().push(association);
                    }
                }
            }
            let models: BTreeSet<_> = self.draughting_models_containing(callout).collect();
            let geometry = (|| -> Result<_, String> {
                let (kind, mut polylines) = self.graphic_geometry(&occurrences)?;
                let first = &polylines[0][0];
                let mut read_planes = BTreeMap::new();
                let mut failures = Vec::new();
                let mut model_planes = BTreeMap::<u64, Vec<u64>>::new();
                for &(id, valid) in self.plane_membership.get(&callout).into_iter().flatten() {
                    for model in self.draughting_models_containing(id) {
                        model_planes.entry(model).or_default().push(id);
                    }
                    let plane = valid.then(|| self.annotation_plane(id)).flatten();
                    if let Some(plane) = plane {
                        if polylines
                            .iter()
                            .flatten()
                            .any(|point| !dot3(&sub3(point, first), &plane.normal).is_zero())
                        {
                            failures.push("the callout's strokes vary in depth relative to its annotation plane");
                        } else {
                            read_planes.insert(id, plane);
                        }
                    } else {
                        failures.push("the callout's annotation plane is unreadable");
                    }
                }
                if read_planes.is_empty()
                    && let Some(reason) = failures.first()
                {
                    return Err((*reason).into());
                }
                for reason in failures {
                    skipped.push(SkippedPmi {
                        entity: format!("#{callout}"),
                        kind: entity.type_name().into(),
                        reason: reason.into(),
                    });
                }
                let refused_local_planes: BTreeSet<_> = model_planes
                    .iter()
                    .filter_map(|(&model, ids)| {
                        ids.iter()
                            .all(|id| !read_planes.contains_key(id))
                            .then_some(model)
                    })
                    .collect();
                let mut candidates = BTreeSet::new();
                candidates.extend(
                    models
                        .iter()
                        .chain(&associated)
                        .chain(model_planes.keys())
                        .copied(),
                );
                let mut ranked = BTreeMap::<_, BTreeSet<&Rational>>::new();
                let mut unreadable = None;
                for model in candidates {
                    let Some((is_view, usable, scale)) = contexts.get(&model) else {
                        continue;
                    };
                    let scale = match scale {
                        Ok(scale) if *usable => scale,
                        Ok(_) => continue,
                        Err(reason) => {
                            unreadable = Some(reason.clone());
                            continue;
                        }
                    };
                    if refused_local_planes.contains(&model) {
                        continue;
                    }
                    ranked
                        .entry((*is_view, !associated.contains(&model)))
                        .or_default()
                        .insert(scale);
                }
                let (_, scales) = ranked.first_key_value().ok_or_else(|| {
                    unreadable.unwrap_or_else(|| "the callout has no known length unit".into())
                })?;
                if scales.len() != 1 {
                    return Err("the callout has conflicting length units".into());
                }
                let scale = (*scales.first().unwrap()).clone();
                let valid_planes = read_planes.keys().copied().collect::<BTreeSet<_>>();
                let planes = read_planes
                    .into_iter()
                    .filter(|(id, _)| {
                        let mut models = self.draughting_models_containing(*id).peekable();
                        models.peek().is_none()
                            || models.any(|model| {
                                contexts.get(&model).is_some_and(|(_, usable, context)| {
                                    *usable && context.as_ref().is_ok_and(|unit| unit == &scale)
                                })
                            })
                    })
                    .map(|(id, mut plane)| {
                        plane.origin_mm = plane.origin_mm.map(|value| &value * &scale);
                        (id, plane)
                    })
                    .collect::<BTreeMap<_, _>>();
                for point in polylines.iter_mut().flatten() {
                    for coordinate in point {
                        *coordinate = &*coordinate * &scale;
                    }
                }
                Ok((
                    kind,
                    polylines,
                    planes,
                    scale,
                    valid_planes,
                    model_planes,
                    refused_local_planes,
                ))
            })();
            let (
                kind,
                polylines_mm,
                planes,
                scale,
                valid_planes,
                model_planes,
                refused_local_planes,
            ) = match geometry {
                Ok(geometry) => geometry,
                Err(reason) => {
                    skipped.push(SkippedPmi {
                        entity: format!("#{callout}"),
                        kind: entity.type_name().into(),
                        reason,
                    });
                    continue;
                }
            };
            let supported: BTreeSet<_> = models
                .iter()
                .chain(model_planes.keys())
                .copied()
                .filter(|model| {
                    !refused_local_planes.contains(model)
                        && contexts.get(model).is_some_and(|(_, usable, context)| {
                            *usable && context.as_ref().is_ok_and(|unit| unit == &scale)
                        })
                })
                .collect();
            callout_scales.insert(callout, (scale, valid_planes, refused_local_planes));
            let unowned_planes: Vec<_> = planes
                .keys()
                .copied()
                .filter(|id| !self.draughting_membership.contains_key(id))
                .collect();
            let mut has_graphics = false;
            for &model in &supported {
                let scope: Vec<_> = std::iter::once(model)
                    .chain(
                        global_models
                            .get(&model)
                            .into_iter()
                            .flatten()
                            .copied()
                            .filter(|global| supported.contains(global)),
                    )
                    .collect();
                let mut equivalent = None;
                'text: for &context in &scope {
                    for &subject in &subjects {
                        match self.callout_text(subject, context) {
                            Ok(Some(text)) => {
                                equivalent = Some(text);
                                break 'text;
                            }
                            Ok(None) => {}
                            Err(reason) => skipped.push(SkippedPmi {
                                entity: format!("#{callout}"),
                                kind: entity.type_name().into(),
                                reason,
                            }),
                        }
                    }
                }
                let key = (callout, model);
                let mut linked = Vec::new();
                let mut presents = BTreeSet::new();
                let mut legacy_aspects = BTreeSet::new();
                let mut faces = Vec::new();
                for association in scope
                    .iter()
                    .flat_map(|model| associations.get(model).into_iter().flatten())
                {
                    let Some(definition) = reference(association.get(2)) else {
                        continue;
                    };
                    let role = string(association.first());
                    let geometry_only =
                        role.as_deref() == Some("PMI presentation to geometry link");
                    if !geometry_only && let Some(name) = by_entity.get(&definition) {
                        linked.push((*name).to_owned());
                        continue;
                    }
                    match self.graphic_faces(definition) {
                        Ok(attached) => faces.extend(attached),
                        Err(reason) => skipped.push(SkippedPmi {
                            entity: format!("#{callout}"),
                            kind: entity.type_name().into(),
                            reason: format!(
                                "cannot resolve graphic attachment #{definition}: {reason}"
                            ),
                        }),
                    }
                    if geometry_only {
                        continue;
                    }
                    if self.aspect_params(definition).is_none()
                        || self.has(definition, "DATUM_FEATURE")
                        || self.has(definition, "PLACED_DATUM_TARGET_FEATURE")
                    {
                        presents.insert(definition);
                    } else if !name.is_empty() && role.as_deref() == Some(&name) {
                        legacy_aspects.insert(definition);
                    }
                }
                if !linked.is_empty() {
                    presented.insert(key, linked);
                    if presents.is_empty() {
                        continue;
                    }
                }
                if kind == "surface roughness" && presents.is_empty() {
                    for aspect in legacy_aspects {
                        let finishes = finishes.get_or_init(|| self.finishes(items));
                        match self.legacy_texture(&name, equivalent.as_deref(), aspect, finishes) {
                            Ok(Some(item)) => {
                                presented.entry(key).or_default().push(item.to_owned())
                            }
                            Ok(None) => {}
                            Err(reason) => skipped.push(SkippedPmi {
                                entity: format!("#{callout}"),
                                kind: entity.type_name().into(),
                                reason,
                            }),
                        }
                    }
                    if presented.contains_key(&key) {
                        continue;
                    }
                }
                faces.sort();
                faces.dedup();
                graphics.insert(
                    key,
                    (
                        GraphicMetadata {
                            text: equivalent,
                            faces: (!faces.is_empty()).then_some(faces),
                            presents: presents.into_iter().map(|id| format!("#{id}")).collect(),
                            planes: scope
                                .iter()
                                .filter_map(|model| model_planes.get(model))
                                .flatten()
                                .copied()
                                .chain(unowned_planes.iter().copied())
                                .inspect(|_| {
                                    #[cfg(test)]
                                    count_plane_lookup();
                                })
                                .collect::<BTreeSet<_>>()
                                .into_iter()
                                .filter_map(|id| planes.get(&id).cloned())
                                .collect(),
                        },
                        Vec::new(),
                    ),
                );
                has_graphics = true;
            }
            if has_graphics {
                drawings.insert(callout, (name, kind, polylines_mm));
            }
        }
        let mut accepted = Vec::new();
        for (&model, entity) in self.g {
            if entity.part("DRAUGHTING_MODEL").is_none() {
                continue;
            }
            let Some(params) = Self::draughting_model(entity) else {
                skipped.push(SkippedPmi {
                    entity: format!("#{model}"),
                    kind: "DRAUGHTING_MODEL".into(),
                    reason: "the draughting model has no readable representation".into(),
                });
                continue;
            };
            let Some(members) = reference_list(params.get(1)) else {
                skipped.push(SkippedPmi {
                    entity: format!("#{model}"),
                    kind: "DRAUGHTING_MODEL".into(),
                    reason: "the draughting model has unreadable members".into(),
                });
                continue;
            };
            let cameras: Vec<u64> = members
                .iter()
                .copied()
                .filter(|member| {
                    self.entity(*member)
                        .is_some_and(|e| e.type_name().starts_with("CAMERA_MODEL"))
                })
                .collect();
            if cameras.is_empty() {
                continue;
            }
            let mut shown = Vec::new();
            for member in &members {
                let Some(entity) = self.entity(*member) else {
                    continue;
                };
                if callout_scales
                    .get(member)
                    .is_some_and(|(_, _, refused)| !refused.contains(&model))
                {
                    shown.push(*member);
                } else if let Some(plane) = entity.part("ANNOTATION_PLANE") {
                    for element in reference_list(plane.get(3)).unwrap_or_default() {
                        if callout_scales
                            .get(&element)
                            .is_some_and(|(_, planes, _)| planes.contains(member))
                        {
                            shown.push(element);
                        }
                    }
                }
            }
            let scale = match &contexts[&model].2 {
                Ok(scale) => scale,
                Err(reason) => {
                    skipped.push(SkippedPmi {
                        entity: format!("#{model}"),
                        kind: "DRAUGHTING_MODEL".into(),
                        reason: reason.clone(),
                    });
                    continue;
                }
            };
            if shown.iter().any(|id| &callout_scales[id].0 != scale) {
                skipped.push(SkippedPmi {
                    entity: format!("#{model}"),
                    kind: "DRAUGHTING_MODEL".into(),
                    reason: "the view and its callouts have conflicting length units".into(),
                });
                continue;
            }
            for camera in cameras {
                let camera_record = match self.camera(camera, scale) {
                    Ok(camera) => camera,
                    Err(reason) => {
                        skipped.push(SkippedPmi {
                            entity: format!("#{camera}"),
                            kind: "CAMERA_MODEL_D3".into(),
                            reason,
                        });
                        continue;
                    }
                };
                let authored = self
                    .entity(camera)
                    .and_then(|entity| string(entity.parts[0].1.first()))
                    .filter(|name| !name.trim().is_empty());
                let has_authored_name = authored.is_some();
                let base = authored
                    .or_else(|| string(params.first()).filter(|name| !name.trim().is_empty()))
                    .unwrap_or_else(|| format!("View #{camera}"));
                accepted.push((camera_record, base, has_authored_name, model, shown.clone()));
            }
        }
        // Every authored name is reserved before a repeat takes a suffix, so a
        // suffix never displaces a later camera's own name.
        let names = catallax_step::pmi::unique_view_names(
            accepted
                .iter()
                .map(|(_, base, authored, _, _)| (base.as_str(), base.as_str(), *authored)),
        );
        let mut views: Vec<SavedView> = Vec::new();
        let mut shown_callouts = BTreeSet::new();
        for ((camera_record, _, _, model, shown), name) in accepted.into_iter().zip(names) {
            let mut view_items: Vec<String> = Vec::new();
            let mut seen_items = BTreeSet::new();
            let mut seen_callouts = BTreeSet::new();
            for callout in shown.into_iter().filter(|id| seen_callouts.insert(*id)) {
                shown_callouts.insert(callout);
                if let Some(items) = presented.get(&(callout, model)) {
                    for item in items {
                        if seen_items.insert(item) {
                            view_items.push(item.clone());
                        }
                    }
                }
                if let Some((_, views)) = graphics.get_mut(&(callout, model)) {
                    views.push(name.clone());
                }
            }
            views.push(SavedView {
                name,
                camera: camera_record,
                items: view_items,
            });
        }
        let mut variants = BTreeMap::new();
        for ((callout, model), (metadata, names)) in graphics {
            if names.is_empty() && (contexts[&model].0 || shown_callouts.contains(&callout)) {
                continue;
            }
            variants
                .entry((callout, metadata))
                .and_modify(|(_, views): &mut (u64, Vec<String>)| {
                    views.extend(names.iter().cloned())
                })
                .or_insert((model, names));
        }
        let mut variants: Vec<_> = variants.into_iter().collect();
        variants.sort_by_key(|((callout, _), (model, _))| (*callout, *model));
        let mut variants = variants.into_iter().peekable();
        let mut graphics = Vec::new();
        while let Some(((callout, metadata), (_, views))) = variants.next() {
            let (name, kind, polylines_mm) =
                if variants.peek().is_some_and(|((id, _), _)| *id == callout) {
                    drawings[&callout].clone()
                } else {
                    drawings
                        .remove(&callout)
                        .expect("the scoped graphic has a drawing")
                };
            graphics.push(GraphicCallout {
                entity: format!("#{callout}"),
                name,
                kind,
                text: metadata.text,
                faces: metadata.faces,
                presents: metadata.presents,
                planes: metadata.planes,
                polylines_mm,
                views,
            });
        }
        (views, graphics)
    }

    /// Editable text on faces (recommended practices, section 7.4): a face
    /// note whose lines have no variable name, or a knurl designation held
    /// under [`KNURL`].
    fn text(&self, id: u64, params: &[Param]) -> Result<Found, String> {
        let [
            Param::Str(_),
            Param::Str(_) | Param::Unset,
            Param::Ref(target),
        ] = params
        else {
            return Err("its text property has unreadable attributes".into());
        };
        let target = *target;
        match self.entity(target).map(Entity::type_name) {
            Some("PRODUCT_DEFINITION" | "PRODUCT_DEFINITION_SHAPE") => {
                return Err("a text note on the whole part is not read".into());
            }
            _ if self.aspect_params(target).is_none() => {
                return Err("a text note on a PMI element is not read".into());
            }
            _ => {}
        }
        let mut items = Vec::new();
        for (_, link) in self.sharing_at(id, "PROPERTY_DEFINITION_REPRESENTATION", 0) {
            let [Param::Ref(property), Param::Ref(representation)] = link else {
                return Err("its text property link is unreadable".into());
            };
            let Some([Param::Str(_), members, Param::Ref(context)]) = self
                .entity(*representation)
                .filter(|entity| entity.parts.len() == 1)
                .and_then(|entity| entity.part("REPRESENTATION"))
            else {
                return Err("its text does not name a representation".into());
            };
            if *property != id || !self.has(*context, "REPRESENTATION_CONTEXT") {
                return Err("its text representation has unreadable attributes".into());
            }
            items.extend(reference_list(Some(members)).ok_or("its text item list is unreadable")?);
        }
        let item = match items.as_slice() {
            [] => return Err("it holds no text".into()),
            [item] => *item,
            _ => return Err("its text has no defined order".into()),
        };
        let fields = self
            .entity(item)
            .and_then(|entity| entity.part("DESCRIPTIVE_REPRESENTATION_ITEM"))
            .ok_or("its text holds an item that is not a string")?;
        let [Param::Str(name), Param::Str(text)] = fields else {
            return Err("its descriptive item has unreadable attributes".into());
        };
        let name = decode(name).ok_or("its text has no readable variable name")?;
        let text = decode(text).ok_or("its text has an unsupported STEP encoding")?;
        let feature = self.one_feature(target)?;
        let kind = match name.as_str() {
            "" => ItemKind::FaceNote { text, feature },
            KNURL => ItemKind::Knurl {
                designation: text,
                feature,
            },
            _ => return Err(format!("a text variable `{name}` is not read")),
        };
        Ok(Found {
            order: id,
            datum_sources: Vec::new(),
            name: self.id_attribute(id),
            kind,
        })
    }

    /// A placed datum target (recommended practices, section 6.6): its datum,
    /// its one face, its `orientation` and sizes. The placement's axis must
    /// point out of the face, the point must lie on the face's plane, and the
    /// whole target must lie on the face within its trim.
    fn target(&self, id: u64, params: &[Param]) -> Result<Found, String> {
        let [
            Param::Str(_),
            Param::Str(raw),
            owner,
            Param::Enum(flag),
            number,
        ] = params
        else {
            return Err("its placed target has invalid attributes".into());
        };
        if flag != "T" {
            return Err("its placed target needs .T. as its product definitional flag".into());
        }
        let description = decode(raw).ok_or("its target description is unreadable")?;
        let owner = reference(Some(owner))
            .filter(|id| self.has(*id, "PRODUCT_DEFINITION_SHAPE"))
            .ok_or("its target has no owning part")?;
        let number = string(Some(number))
            .and_then(|text| text.trim().parse::<u32>().ok())
            .filter(|number| *number > 0)
            .ok_or("its target number is not a positive whole number")?;
        let mut datums = Vec::new();
        for user in self.sharing.get(&id).map_or(&[][..], Vec::as_slice) {
            if let Some(fields) = self
                .entity(*user)
                .and_then(|e| e.part("SHAPE_ASPECT_RELATIONSHIP"))
                && (string(fields.get(1)).as_deref() == Some(catallax_step::pmi::DATUM_TARGET)
                    || fields.iter().any(|field| {
                        references(Some(field))
                            .into_iter()
                            .any(|id| self.has(id, "DATUM"))
                    }))
            {
                let [Param::Str(_), description, from, to] = fields else {
                    return Err("its datum relationship has invalid attributes".into());
                };
                if reference(Some(from)) != Some(id)
                    || string(Some(description)).as_deref()
                        != Some(catallax_step::pmi::DATUM_TARGET)
                {
                    return Err("its datum relationship is unreadable".into());
                }
                let related = reference(Some(to))
                    .filter(|id| self.has(*id, "DATUM"))
                    .ok_or("its datum relationship has no datum")?;
                datums.push(related);
            }
        }
        let [datum] = datums.as_slice() else {
            return Err("it does not belong to exactly one datum".into());
        };
        if self
            .entity(*datum)
            .and_then(|datum| datum.part("DATUM"))
            .and_then(|fields| reference(fields.get(2)))
            != Some(owner)
        {
            return Err("its datum belongs to another part".into());
        }
        let letter = self.datum_letter(*datum).ok_or("its datum has no letter")?;
        let usage = self.target_face_usage(id, Some(owner))?;
        let [face] = usage.faces.as_slice() else {
            return Err("its face feature names more than one face".into());
        };
        let mut representations = Vec::new();
        for (property, _) in self.sharing_at(id, "PROPERTY_DEFINITION", 2) {
            for (_, link) in self.sharing_at(property, "SHAPE_DEFINITION_REPRESENTATION", 0) {
                representations.extend(reference(link.get(1)));
            }
        }
        let [representation] = representations.as_slice() else {
            return Err("its parameters are not one shape representation".into());
        };
        let representation = self
            .entity(*representation)
            .and_then(|entity| entity.part("SHAPE_REPRESENTATION_WITH_PARAMETERS"))
            .ok_or("its parameters are not a shape representation with parameters")?;
        let context =
            reference(representation.get(2)).ok_or("its parameters have no unit context")?;
        let scale = self.context_millimetres(context)?;
        let (mut orientation, mut length, mut width, mut diameter) = (None, None, None, None);
        let [Param::Str(_), parameters, _] = representation else {
            return Err("its parameter representation has invalid attributes".into());
        };
        for item in reference_list(Some(parameters))
            .ok_or("its parameter list is not a flat set of distinct items")?
        {
            if let Some(placement) = self.placement(item) {
                if placement.name != ORIENTATION {
                    return Err(format!(
                        "its parameters include a placement named `{}`",
                        placement.name
                    ));
                }
                if orientation.replace(placement).is_some() {
                    return Err("it has more than one orientation".into());
                }
                continue;
            }
            let Some((name, value)) = self.length(item) else {
                let kind = self
                    .entity(item)
                    .map_or("missing entity", Entity::type_name);
                return Err(format!("its parameters include a {kind}"));
            };
            let slot = match name.as_str() {
                TARGET_LENGTH => &mut length,
                TARGET_WIDTH => &mut width,
                TARGET_DIAMETER => &mut diameter,
                other => return Err(format!("its parameters include `{other}`")),
            };
            if slot.replace(value).is_some() {
                return Err(format!("it states `{name}` twice"));
            }
        }
        let orientation = orientation.ok_or("it has no orientation")?;
        let direction = orientation.reference;
        let kind = match (description.as_str(), length, width, diameter) {
            ("point", None, None, None) => TargetKind::Point,
            ("line", Some(length_mm), None, None) => TargetKind::Line {
                length_mm,
                direction: direction.clone(),
            },
            ("circle", None, None, Some(diameter_mm)) => {
                TargetKind::Area(TargetArea::Circular { diameter_mm })
            }
            ("rectangle", Some(length_mm), Some(width_mm), None) => {
                TargetKind::Area(TargetArea::Rectangular {
                    length_mm,
                    width_mm,
                    direction,
                })
            }
            ("point" | "line" | "circle" | "rectangle", ..) => {
                return Err(format!("its sizes do not fit a {description} target"));
            }
            (other, ..) => return Err(format!("a `{other}` datum target is not read")),
        };
        let (_, outward) = self
            .outward_plane(face)
            .ok_or("a datum target needs a planar face with an oriented boundary")?;
        if !is_zero3(&cross3(&orientation.axis, &outward))
            || dot3(&orientation.axis, &outward) <= Rational::zero()
        {
            return Err("its orientation does not point out of its face".into());
        }
        let target = DatumTarget {
            datum: letter.clone(),
            number,
            face: face.clone(),
            point_mm: orientation.origin.clone().map(|value| &value * &scale),
            kind,
        };
        let face_scale = self.usage_scale(&usage)?;
        let boundary = self.face_boundary(face, &face_scale).ok_or(
            "its face's boundary is not lines and circles, so the target cannot be checked on it",
        )?;
        match off_face(&boundary, &target, &mut Decider::default()) {
            Ok(None) => {}
            Ok(Some(reason)) => return Err(reason.into()),
            Err(refusal) => {
                return Err(format!(
                    "the target could not be checked on its face: {}",
                    refusal.detail
                ));
            }
        }
        Ok(Found {
            order: id,
            datum_sources: vec![*datum],
            name: Some(
                self.id_attribute(id)
                    .unwrap_or_else(|| format!("Datum target {letter}{number}")),
            ),
            kind: ItemKind::DatumTarget(target),
        })
    }

    fn texture(&self, id: u64, params: &[Param]) -> Result<Found, String> {
        let mut measures = Vec::new();
        for item in references(params.get(1)) {
            match self.entity(item).map(Entity::type_name) {
                Some("VALUE_RANGE") => return Err("its value is a range".into()),
                Some("DESCRIPTIVE_REPRESENTATION_ITEM") => {}
                _ => measures.push(self.length(item).ok_or("its value is not a length")?),
            }
        }
        let [(parameter, millimetres)] = <[(String, Rational); 1]>::try_from(measures)
            .map_err(|_| "it does not have exactly one value")?;
        let uses = self.sharing_at(id, "PROPERTY_DEFINITION_REPRESENTATION", 1);
        let property = uses
            .first()
            .and_then(|(_, params)| reference(params.first()))
            .ok_or("it belongs to no property")?;
        let fields = self
            .entity(property)
            .filter(|e| e.type_name() == "PROPERTY_DEFINITION")
            .map(|e| e.parts[0].1.as_slice())
            .ok_or("it belongs to no property")?;
        let aspect = reference(fields.get(2))
            .filter(|aspect| self.aspect_params(*aspect).is_some())
            .ok_or("it is not attached to a feature")?;
        let process = string(fields.get(1))
            .and_then(|phrase| Process::of_phrase(&phrase))
            .unwrap_or_default();
        Ok(Found {
            order: property,
            datum_sources: Vec::new(),
            name: self.id_attribute(property),
            kind: ItemKind::Texture(SurfaceTexture {
                parameter,
                value: &millimetres * &Rational::from_i64(1000),
                process,
                feature: self.one_feature(aspect)?,
            }),
        })
    }

    /// The notes written as user defined attributes of the product.
    fn assembly_presentation(&self, shapes: &BTreeMap<u64, u64>) -> BTreeMap<u64, Vec<SkippedPmi>> {
        let mut out = BTreeMap::<_, Vec<_>>::new();
        let mut representation_owners = BTreeMap::<_, BTreeSet<_>>::new();
        let mut models = BTreeMap::<_, BTreeSet<_>>::new();
        for (&id, entity) in self.g {
            if let Some(fields) = entity.part("SHAPE_DEFINITION_REPRESENTATION")
                && let (Some(shape), Some(rep)) =
                    (reference(fields.first()), reference(fields.get(1)))
                && shapes.contains_key(&shape)
            {
                representation_owners.entry(rep).or_default().insert(shape);
            }
            if let Some(fields) = entity.part("DRAUGHTING_MODEL_ITEM_ASSOCIATION")
                && let (Some(definition), Some(model)) =
                    (reference(fields.get(2)), reference(fields.get(3)))
            {
                models
                    .entry(model)
                    .or_default()
                    .extend(self.owner_shapes(definition));
            }
            if entity.part("DRAUGHTING_MODEL").is_some() {
                models.entry(id).or_default();
            }
        }
        for (model, mut owners) in models {
            let Some(entity) = self
                .entity(model)
                .filter(|entity| entity.part("DRAUGHTING_MODEL").is_some())
            else {
                continue;
            };
            let fields = Self::draughting_model(entity);
            let members = references(fields.and_then(|fields| fields.get(1)));
            for &member in &members {
                let mapped = self
                    .entity(member)
                    .and_then(|e| e.part("MAPPED_ITEM"))
                    .and_then(|fields| reference(fields.get(1)))
                    .and_then(|id| self.entity(id)?.part("REPRESENTATION_MAP"))
                    .and_then(|fields| reference(fields.get(1)));
                if let Some(shapes) = mapped.and_then(|rep| representation_owners.get(&rep)) {
                    owners.extend(shapes);
                }
            }
            let has_view = members.iter().any(|id| {
                self.entity(*id)
                    .is_some_and(|e| e.type_name().starts_with("CAMERA_MODEL"))
            });
            let has_graphics = members.iter().any(|id| {
                self.entity(*id).is_some_and(|e| {
                    e.part("ANNOTATION_PLANE").is_some() || Self::graphic_callout(e).is_some()
                })
            });
            if fields.is_some() && !(has_view || has_graphics) {
                continue;
            }
            let diagnostic = SkippedPmi {
                entity: format!("#{model}"),
                kind: "DRAUGHTING_MODEL".into(),
                reason: if fields.is_none() {
                    "the assembly draughting model has no readable representation"
                } else if has_view {
                    "assembly saved-view presentation is not read"
                } else {
                    "assembly graphical presentation is not read"
                }
                .into(),
            };
            owners.retain(|owner| shapes.contains_key(owner));
            if owners.is_empty() {
                owners.extend(shapes.keys().copied());
            }
            for owner in owners {
                out.entry(owner).or_default().push(diagnostic.clone());
            }
        }
        out
    }

    fn part_notes(&self, scope: Option<(u64, u64)>) -> PartNotes {
        let mut notes = PartNotes::default();
        let product = scope.map(|(product, _)| product).or_else(|| {
            let mut products = self
                .g
                .keys()
                .copied()
                .filter(|&id| self.has(id, "PRODUCT_DEFINITION"));
            let product = products.next()?;
            products.next().is_none().then_some(product)
        });
        if product.is_some_and(|id| self.has_asme_standard(id)) {
            notes.standard = Some(catallax_step::pmi::DimensioningStandard::AsmeY14_5_2018);
        }
        let mut numbered = Vec::new();
        let candidates: Box<dyn Iterator<Item = (&u64, &Entity)>> = match scope {
            Some((definition, shape)) => Box::new(
                [definition, shape]
                    .into_iter()
                    .flat_map(|target| self.sharing.get(&target).into_iter().flatten())
                    .collect::<BTreeSet<_>>()
                    .into_iter()
                    .filter_map(|id| self.entity(*id).map(|entity| (id, entity))),
            ),
            None => Box::new(self.g.iter()),
        };
        for (id, entity) in candidates {
            if entity.type_name() != "PROPERTY_DEFINITION" || entity.parts.len() != 1 {
                continue;
            }
            let params = entity.parts[0].1.as_slice();
            if string(params.get(1)).as_deref() != Some("user defined attribute") {
                continue;
            }
            let on_product = reference(params.get(2)).is_some_and(|target| match scope {
                Some((definition, shape)) => target == definition || target == shape,
                None => {
                    self.has(target, "PRODUCT_DEFINITION")
                        || self.has(target, "PRODUCT_DEFINITION_SHAPE")
                }
            });
            let Some(name) = string(params.first()).filter(|_| on_product) else {
                continue;
            };
            let text = self.attribute_text(*id);
            let Some(text) = text.filter(|text| !text.trim().is_empty()) else {
                continue;
            };
            if name == "general tolerance" {
                notes.general_tolerance.get_or_insert(text);
            } else if name == "material" {
                notes.material.get_or_insert(text);
            } else if let Some(rest) = name.strip_prefix("note") {
                let rank = rest.trim().parse::<u64>().unwrap_or(u64::MAX);
                numbered.push((rank, *id, text));
            }
        }
        numbered.sort();
        notes.notes = numbered.into_iter().map(|(_, _, text)| text).collect();
        notes
    }
}

/// Reads the manufacturing information of a STEP file.
///
/// Faces are named by entity, such as `#17`: the keys an import of the same
/// bytes gives its faces. A dimension's nominal is the value the file states,
/// in millimetres or degrees; the caller decides what to do when the geometry
/// disagrees.
///
/// Coordinates are those the bodies open in: what belongs to a part that an
/// assembly places is where the part's first body is.
///
/// Refuses only a file that is not readable Part 21 text. What cannot be
/// represented is listed in [`StepPmi::skipped`].
pub fn read_step_pmi(bytes: &[u8]) -> Result<StepPmi, ImportRefusal> {
    let source = ParsedStep::from_graph(parse(bytes)?);
    let dec = &mut Decider::default();
    // Which way a face looks is asked only for an item on it.
    let marked = has_items(source.source_graph()).then(|| {
        let placed = source.clone().in_place(dec)?;
        placed.settled(None, dec)
    });
    let placed = match marked {
        Some(Ok(placed)) => Ok(placed),
        _ => source.assembled(None, false, dec),
    };
    // A file whose assembly cannot be read has no bodies, and still its notes.
    let source = placed.unwrap_or(source);
    Ok(read_pmi(&Reader::new(source.source_graph())))
}

/// Reads the manufacturing information a STEP file ties to each of the product
/// definitions `definitions`, by entity number: its items and notes, in the
/// same order. This is how the information of a product that places others is
/// read: its items name faces of the parts it places, by the entity numbers the
/// file gives them, and coordinates are those of the parts as written.
///
/// Refuses only a file that is not readable Part 21 text.
pub fn read_step_pmi_of(bytes: &[u8], definitions: &[u64]) -> Result<Vec<StepPmi>, ImportRefusal> {
    let graph = parse(bytes)?;
    let graph = if has_items(&graph) {
        marked(graph)
    } else {
        graph
    };
    let reader = Reader::new(&graph);
    let mut owned = BTreeMap::<BTreeSet<u64>, Vec<u64>>::new();
    for (&id, entity) in &graph {
        if let Some(item) = candidate(id, entity) {
            owned
                .entry(reader.candidate_owners(&item))
                .or_default()
                .push(id);
        }
    }
    let shapes: BTreeMap<u64, u64> = definitions
        .iter()
        .flat_map(|&definition| {
            reader
                .shapes_of(definition)
                .into_iter()
                .map(move |shape| (shape, definition))
        })
        .collect();
    let mut presentation = reader.assembly_presentation(&shapes);
    Ok(definitions
        .iter()
        .map(|&definition| {
            let own: BTreeSet<u64> = reader.shapes_of(definition).into_iter().collect();
            let Some(&shape) = own.first() else {
                return StepPmi::default();
            };
            // What is tied to this product alone, not to one it places.
            let items = owned
                .iter()
                .filter(|(owners, _)| !owners.is_empty() && owners.is_subset(&own))
                .flat_map(|(_, items)| items)
                .filter_map(|id| candidate(*id, graph.get(id)?));
            let mut read = read_items(&reader, items).report(&reader, Some((definition, shape)));
            for shape in &own {
                read.skipped
                    .extend(presentation.remove(shape).unwrap_or_default());
            }
            read
        })
        .collect())
}

/// Whether a file has any item that is read from it.
fn has_items(graph: &Graph) -> bool {
    let mut all = graph.iter();
    all.any(|(&id, entity)| candidate(id, entity).is_some())
}

/// A graph with every face marked as it lies, its parts where they are written. One that
/// cannot be read so stays as it is.
fn marked(graph: Graph) -> Graph {
    let source = ParsedStep::from_graph(graph);
    let marked = source.clone().settled(None, &mut Decider::default());
    marked.unwrap_or(source).into_graph()
}

fn read_pmi(reader: &Reader<'_>) -> StepPmi {
    let candidates = reader
        .g
        .iter()
        .filter_map(|(&id, entity)| candidate(id, entity));
    if reader
        .g
        .values()
        .filter(|entity| entity.part("PRODUCT_DEFINITION").is_some())
        .nth(1)
        .is_none()
    {
        return read_items(reader, candidates).report(reader, None);
    }
    let mut groups = BTreeMap::<_, Vec<_>>::new();
    for item in candidates {
        groups
            .entry(reader.candidate_owners(&item))
            .or_default()
            .push(item);
    }
    let mut all = ReadItems::default();
    for group in groups.into_values() {
        let ReadItems {
            items,
            lowers,
            skipped,
        } = read_items(reader, group);
        all.items.extend(items);
        all.lowers.extend(lowers);
        all.skipped.extend(skipped);
    }
    all.items
        .sort_by_key(|(source, item)| (!matches!(item.kind, ItemKind::Datum(_)), *source));
    let mut names = PartValidator::<String>::default();
    for (_, item) in &mut all.items {
        item.id = names.assign_name(std::mem::take(&mut item.id));
    }
    all.report(reader, None)
}

pub(crate) fn read_assembly_pmi(
    graph: &Graph,
    shapes: &BTreeMap<u64, u64>,
) -> Result<BTreeMap<u64, StepPmi>, ImportRefusal> {
    let reader = Reader::new(graph);
    let mut items = BTreeMap::<u64, Vec<Candidate<'_>>>::new();
    // PMI no single part owns. An assembly has no PMI list of its own, so
    // each part reports it.
    let mut unowned = Vec::new();
    for item in graph
        .iter()
        .filter_map(|(&id, entity)| candidate(id, entity))
    {
        let mut owners = reader.candidate_owners(&item);
        if matches!(item.kind, PmiKind::Text)
            && let Some(definition) = item
                .entity
                .part("PROPERTY_DEFINITION")
                .and_then(|fields| reference(fields.get(2)))
                .filter(|definition| reader.has(*definition, "PRODUCT_DEFINITION"))
        {
            owners.extend(
                shapes
                    .iter()
                    .filter_map(|(&shape, &leaf)| (leaf == definition).then_some(shape)),
            );
        }
        // The one part the item's surviving links reach reads it, and refuses
        // it there with its reason if a link is broken.
        let leaves: Vec<u64> = owners
            .iter()
            .copied()
            .filter(|id| shapes.contains_key(id))
            .collect();
        let [owner] = leaves.as_slice() else {
            unowned.push(SkippedPmi {
                entity: format!("#{}", item.id),
                kind: item.entity.type_name().into(),
                reason: if leaves.is_empty() {
                    "it is attached to no part of the assembly, so no part reads it".into()
                } else {
                    format!(
                        "it is attached to {} parts of the assembly, not one",
                        leaves.len()
                    )
                },
            });
            continue;
        };
        items.entry(*owner).or_default().push(item);
    }
    let mut presentation = reader.assembly_presentation(shapes);
    Ok(shapes
        .iter()
        .map(|(&shape, &definition)| {
            let mut pmi = read_items(&reader, items.remove(&shape).unwrap_or_default())
                .report(&reader, Some((definition, shape)));
            pmi.skipped
                .extend(presentation.remove(&shape).unwrap_or_default());
            pmi.skipped.extend(unowned.iter().cloned());
            (shape, pmi)
        })
        .collect())
}

enum PmiKind {
    Unread(&'static str, &'static str),
    Datum,
    Target,
    Text,
    Size,
    Location,
    BasicAngle,
    Texture,
    Tolerance(Characteristic),
}

struct Candidate<'a> {
    id: u64,
    entity: &'a Entity,
    kind: PmiKind,
}

fn candidate(id: u64, entity: &Entity) -> Option<Candidate<'_>> {
    let name = entity.type_name();
    let kind = if let Some(&(part, reason)) =
        UNREAD.iter().find(|(part, _)| entity.part(part).is_some())
    {
        PmiKind::Unread(part, reason)
    } else if name == "DATUM" && entity.parts.len() == 1 {
        PmiKind::Datum
    } else if name == "PLACED_DATUM_TARGET_FEATURE" && entity.parts.len() == 1 {
        PmiKind::Target
    } else if name == "PROPERTY_DEFINITION"
        && entity.parts.len() == 1
        && string(entity.parts[0].1.first()).as_deref() == Some(SEMANTIC_TEXT)
    {
        PmiKind::Text
    } else if name == "DIMENSIONAL_SIZE" && entity.parts.len() == 1 {
        PmiKind::Size
    } else if entity.part("ANGULAR_LOCATION").is_some() {
        PmiKind::BasicAngle
    } else if entity.part("DIMENSIONAL_LOCATION").is_some() {
        PmiKind::Location
    } else if name == "SURFACE_TEXTURE_REPRESENTATION" && entity.parts.len() == 1 {
        PmiKind::Texture
    } else {
        PmiKind::Tolerance(
            entity
                .parts
                .iter()
                .find_map(|(part, _)| Characteristic::of_entity(part))?,
        )
    };
    Some(Candidate { id, entity, kind })
}

#[derive(Default)]
struct ReadItems {
    items: Vec<(u64, Item<String>)>,
    lowers: BTreeMap<u64, u64>,
    skipped: Vec<SkippedPmi>,
}

impl ReadItems {
    fn report(self, reader: &Reader<'_>, scope: Option<(u64, u64)>) -> StepPmi {
        let Self {
            items,
            lowers,
            mut skipped,
        } = self;
        let (views, graphics) = match scope {
            None => reader.presentation(&items, &lowers, &mut skipped),
            Some(_) => (Vec::new(), Vec::new()),
        };
        let sources = items
            .iter()
            .map(|(entity, item)| (item.id.clone(), format!("#{entity}")))
            .collect();
        StepPmi {
            sources,
            pmi: Pmi {
                items: items.into_iter().map(|(_, item)| item).collect(),
                part: reader.part_notes(scope),
                views,
            },
            skipped,
            graphics,
        }
    }
}

fn read_items<'a>(
    reader: &Reader<'a>,
    candidates: impl IntoIterator<Item = Candidate<'a>>,
) -> ReadItems {
    let mut datums = Vec::new();
    let mut later = Vec::new();
    let mut skipped = Vec::new();
    let mut skip = |id: u64, kind: &str, reason: String| {
        skipped.push(SkippedPmi {
            entity: format!("#{id}"),
            kind: kind.to_owned(),
            reason,
        });
    };
    // A lower composite segment is read with its upper one.
    let mut lowers = Vec::new();
    for Candidate { id, entity, kind } in candidates {
        let read = match kind {
            PmiKind::Unread(part, reason) => {
                skip(id, part, reason.to_owned());
                continue;
            }
            PmiKind::Datum => reader.datum(id),
            PmiKind::Target => reader.target(id, &entity.parts[0].1),
            PmiKind::Text => reader.text(id, &entity.parts[0].1),
            PmiKind::Size => reader.size(id, &entity.parts[0].1),
            PmiKind::Location => reader.location(id),
            PmiKind::BasicAngle => reader.basic_angle(id, entity.part("ANGULAR_LOCATION").unwrap()),
            PmiKind::Texture => reader.texture(id, &entity.parts[0].1),
            PmiKind::Tolerance(characteristic) => match reader.composite_link(id) {
                Ok(Some((upper, lower))) if id == lower => {
                    lowers.push((id, entity.type_name(), upper));
                    continue;
                }
                Ok(link) => reader.tolerance(id, characteristic, link.map(|(_, lower)| lower)),
                Err(reason) => Err(reason),
            },
        };
        let kind = entity.type_name();
        match read {
            Ok(item) if matches!(item.kind, ItemKind::Datum(_)) => datums.push((kind, item)),
            Ok(item) => later.push((kind, item)),
            Err(reason) => skip(id, kind, reason),
        }
    }
    // A tolerance needs its datums, so datums are settled first.
    datums.sort_by_key(|(_, item)| item.order);
    later.sort_by_key(|(_, item)| item.order);
    let mut validator = PartValidator::default();
    let mut conflicting_letters = BTreeSet::new();
    let mut accepted_datums = BTreeSet::new();
    let mut rejected_targets = BTreeSet::new();
    let targets: BTreeMap<_, _> = later
        .iter()
        .filter_map(|(_, item)| {
            if let ItemKind::DatumTarget(target) = &item.kind {
                Some((item.order, (&item.kind, target)))
            } else {
                None
            }
        })
        .collect();
    for (kind, item) in &mut datums {
        let ItemKind::Datum(datum) = &item.kind else {
            unreachable!("datums were collected separately");
        };
        let name = item.name.take();
        let letter = datum.letter.as_str();
        if let Err(error) = datum.validate_letter() {
            skip(item.order, kind, error.to_string());
            continue;
        }
        let mut local = PartValidator::default();
        local
            .accept_datum(datum)
            .expect("the first datum cannot conflict");
        let mut bad_target = None;
        let Ok(linked_targets) = reader.placed_targets(item.order) else {
            unreachable!("the datum's target relationships were read");
        };
        for target in linked_targets {
            match targets.get(&target) {
                Some((kind, target_item)) => {
                    if let Err(error) = local
                        .check_kind(kind)
                        .and_then(|()| local.accept_target(target_item))
                    {
                        bad_target.get_or_insert(target);
                        rejected_targets.insert(target);
                        skip(target, "PLACED_DATUM_TARGET_FEATURE", error.to_string());
                    }
                }
                None => {
                    bad_target.get_or_insert(target);
                }
            }
        }
        if let Some(target) = bad_target {
            skip(
                item.order,
                kind,
                format!("its datum target #{target} was not read"),
            );
            continue;
        }
        if let Err(error) = validator.accept_datum(datum) {
            let reason = match error {
                ItemError::DuplicateDatumFeature if conflicting_letters.insert(letter) => {
                    "its feature already carries a datum".into()
                }
                ItemError::DuplicateDatumFeature => ItemError::DuplicateDatum(letter).to_string(),
                error => error.to_string(),
            };
            skip(item.order, kind, reason);
            continue;
        }
        accepted_datums.insert(item.order);
        item.name = Some(validator.assign_name(name.unwrap_or_else(|| format!("Datum {letter}"))));
    }
    drop(targets);
    for (kind, item) in &mut later {
        let name = item.name.take();
        if rejected_targets.contains(&item.order) {
            continue;
        }
        if let Some(source) = item
            .datum_sources
            .iter()
            .find(|source| !accepted_datums.contains(source))
        {
            let letter = reader.datum_letter(*source).unwrap_or_default();
            let reason = if conflicting_letters.contains(letter.as_str())
                && !validator.contains_datum(&letter)
            {
                ItemError::UndefinedDatum(&letter).to_string()
            } else {
                format!("it refers to datum {letter}, which was not read")
            };
            skip(item.order, kind, reason);
            continue;
        }
        if let Err(error) = validator.check_kind(&item.kind) {
            skip(item.order, kind, error.to_string());
            continue;
        }
        let base = name.unwrap_or_else(|| format!("#{}", item.order));
        item.name = Some(validator.assign_name(base));
    }
    let mut paired_lowers = BTreeMap::new();
    for (id, kind, upper) in lowers {
        paired_lowers.insert(id, upper);
        let read = later.iter().any(|(_, item)| {
            item.order == upper
                && item.name.is_some()
                && matches!(
                    &item.kind,
                    ItemKind::Position(PositionControl {
                        frame: PositionFrame::Composite { .. },
                        ..
                    })
                )
        });
        if !read {
            skip(
                id,
                kind,
                format!(
                    "it is the lower segment of the composite frame #{upper}, which was not read"
                ),
            );
        }
    }
    drop(validator);
    // Each read item with the entity it was read from.
    let items: Vec<(u64, Item<String>)> = datums
        .into_iter()
        .chain(later)
        .filter_map(|(_, item)| {
            Some((
                item.order,
                Item {
                    id: item.name?,
                    kind: item.kind,
                },
            ))
        })
        .collect();
    ReadItems {
        items,
        lowers: paired_lowers,
        skipped,
    }
}

/// One edit of a source file's PMI.
#[derive(Clone, PartialEq, Eq, Debug)]
pub enum PmiEdit {
    /// Gives a geometric tolerance a new zone value in millimetres.
    ToleranceValue {
        /// The item's source entity (such as `#412`) from [`StepPmi::sources`].
        source: String,
        /// The new value.
        value: Rational,
    },
}

fn patch_refusal(what: impl std::fmt::Display) -> Refusal {
    Refusal::new("step.pmi-patch", what.to_string())
}

struct EditedTolerance {
    root: u64,
    owner: u64,
    name: String,
    faces: BTreeSet<String>,
    old_mm: Rational,
    accuracy_mm: Rational,
    mm_per_unit: Rational,
    /// The file's conversion-based length units: lower-case name and the
    /// millimetres in one.
    declared_units: Vec<(String, Rational)>,
}

impl EditedTolerance {
    fn matches_old(&self, millimetres: &Rational) -> bool {
        (&millimetres.abs() - &self.old_mm).abs() <= self.accuracy_mm
    }

    fn matches_text_number(&self, numeric: &str, suffix: &str) -> bool {
        let Ok(value) = Rational::parse(numeric) else {
            return false;
        };
        let unit: String = suffix
            .trim_start()
            .chars()
            .take_while(|c| c.is_alphabetic())
            .collect();
        let imperial: &[(&[&str], i64, i64)] = &[
            (&["in", "inch", "inches"], 254, 10),
            (&["ft", "foot", "feet"], 3048, 10),
            (&["mil", "mils", "thou"], 254, 10_000),
            (
                &["µin", "μin", "uin", "microinch", "microinches"],
                254,
                10_000_000,
            ),
        ];
        let unit_lower = unit.to_lowercase();
        let fixed = si_millimetres(&unit, true)
            .or_else(|| match unit_lower.as_str() {
                "mm" | "cm" | "m" => si_millimetres(&unit_lower, true),
                "μm" | "µm" | "um" | "micron" | "microns" => si_millimetres("µm", true),
                _ => None,
            })
            .or_else(|| {
                let &(_, numerator, denominator) = imperial
                    .iter()
                    .find(|(names, _, _)| names.contains(&unit_lower.as_str()))?;
                Rational::from_ratio(numerator, denominator)
            });
        // A unit the file declares converts by its declaration, whether the
        // text spells it in the singular or the plural.
        let declared = self.declared_units.iter().filter(|(name, _)| {
            !unit_lower.is_empty()
                && (unit_lower == *name
                    || ["s", "es"].iter().any(|plural| {
                        unit_lower.strip_suffix(*plural) == Some(name.as_str())
                            || name.strip_suffix(*plural) == Some(unit_lower.as_str())
                    }))
        });
        let mut named = fixed
            .iter()
            .chain(declared.map(|(_, scale)| scale))
            .peekable();
        if named.peek().is_some() {
            return named.any(|scale| self.matches_old(&(&value * scale)));
        }
        // No unit is named, or none that is known: every unit is tried, the
        // file's declared ones included.
        self.matches_old(&(&value * &self.mm_per_unit))
            || si_length_scales()
                .chain(
                    imperial
                        .iter()
                        .filter_map(|&(_, n, d)| Rational::from_ratio(n, d)),
                )
                .any(|scale| self.matches_old(&(&value * &scale)))
            || self
                .declared_units
                .iter()
                .any(|(_, scale)| self.matches_old(&(&value * scale)))
    }

    fn stale_text(&self, text: &str) -> bool {
        let mut at = 0;
        let mut literal_end = None;
        while at < text.len() {
            // A sign, a range dash or a plus-minus before a number is not
            // read: any number of the old magnitude counts as stale.
            let tail = &text[at..];
            let digits = |s: &str| s.bytes().take_while(u8::is_ascii_digit).count();
            let whole = digits(tail);
            if whole != 0 && at > 0 && text.as_bytes()[at - 1] == b'#' {
                at += whole;
                literal_end = Some(at);
                if tail[whole..]
                    .strip_prefix(['.', ','])
                    .is_some_and(|after| after.starts_with(char::is_whitespace))
                {
                    at += 1;
                }
                continue;
            }
            let separator = tail[whole..].trim_start();
            let mut end = whole;
            let mut fraction = "";
            let mut after_separator = None;
            if let Some(fraction_text) = separator.strip_prefix(['.', ',']) {
                let after = fraction_text.trim_start();
                let count = digits(after);
                if count != 0 {
                    fraction = &after[..count];
                    end = tail.len() - after.len() + count;
                    if literal_end != Some(at)
                        && (separator.starts_with(',')
                            || separator.len() != tail[whole..].len()
                            || after.len() != fraction_text.len()
                            || (whole == 0 && text[..at].ends_with(char::is_alphanumeric)))
                    {
                        if whole != 0 && self.matches_text_number(&tail[..whole], &tail[whole..]) {
                            return true;
                        }
                        after_separator = Some(end - count);
                    }
                }
            }
            if whole == 0 && fraction.is_empty() {
                at += tail.chars().next().expect("nonempty text").len_utf8();
                continue;
            }
            let mut numeric = String::from(if whole == 0 { "0" } else { &tail[..whole] });
            if !fraction.is_empty() {
                numeric.push('.');
                numeric.push_str(fraction);
            }
            let suffix = &tail[end..];
            let exponent = suffix.trim_start();
            let mut after_mantissa = None;
            if let Some(exponent_body) = exponent.strip_prefix(['e', 'E']) {
                let signed = exponent_body.trim_start();
                let unsigned = signed.strip_prefix(['+', '-']).unwrap_or(signed);
                let exponent_digits = unsigned.trim_start();
                let count = digits(exponent_digits);
                if count != 0 {
                    if suffix.len() != exponent.len()
                        || exponent_body.len() != signed.len()
                        || unsigned.len() != exponent_digits.len()
                    {
                        if self.matches_text_number(&numeric, suffix) {
                            return true;
                        }
                        after_mantissa = Some(end);
                    }
                    numeric.push('e');
                    numeric.push_str(&signed[..signed.len() - unsigned.len()]);
                    numeric.push_str(&exponent_digits[..count]);
                    end = tail.len() - exponent_digits.len() + count;
                }
            }
            if self.matches_text_number(&numeric, &tail[end..]) {
                return true;
            }
            at += after_separator.or(after_mantissa).unwrap_or(end);
        }
        false
    }

    fn check_dependencies(
        &self,
        reader: &Reader<'_>,
        scoped: &StepPmi,
        replacement: u64,
    ) -> Result<(), Refusal> {
        let refuse = |id, kind| {
            patch_refusal(format!(
                "{}: #{id} ({kind}) may still depend on the old value",
                self.name,
            ))
        };
        let mut attached = BTreeSet::from([self.root]);
        for item in &scoped.pmi.items {
            if item
                .kind
                .faces()
                .into_iter()
                .any(|face| self.faces.contains(face))
            {
                let source = scoped.sources[&item.id][1..]
                    .parse()
                    .expect("scoped PMI records their source entity numbers");
                attached.insert(source);
            }
        }
        for &id in reader.g.keys() {
            if attached.contains(&id) {
                continue;
            }
            match reader.attached_faces(id) {
                Ok(Some(faces))
                    if faces.iter().any(|face| self.faces.contains(face))
                        && reader.owner_shapes(id).contains(&self.owner) =>
                {
                    attached.insert(id);
                }
                _ => {}
            }
        }
        let shared_representation = |entity: &Entity| {
            entity.parts.iter().any(|(kind, _)| {
                (kind.ends_with("SHAPE_REPRESENTATION")
                    && kind != "CONTEXT_DEPENDENT_SHAPE_REPRESENTATION")
                    || kind == "DRAUGHTING_MODEL"
            })
        };
        let shared_context = |entity: &Entity| {
            entity.parts.iter().any(|(kind, _)| {
                kind.ends_with("REPRESENTATION_CONTEXT")
                    || matches!(
                        kind.as_str(),
                        "PRODUCT_DEFINITION"
                            | "PRODUCT_DEFINITION_SHAPE"
                            | "CONTEXT_DEPENDENT_SHAPE_REPRESENTATION"
                            | "ADVANCED_FACE"
                            | "FACE_SURFACE"
                            | "NAMED_UNIT"
                    )
            })
        };
        fn representation_layout<'a>(
            reader: &Reader<'_>,
            entity: &'a Entity,
        ) -> Option<&'a [Param]> {
            let fields = entity
                .part("REPRESENTATION")
                .or_else(|| (entity.parts.len() == 1).then(|| entity.parts[0].1.as_slice()))?;
            let [Param::Str(_), Param::List(_), Param::Ref(context), ..] = fields else {
                return None;
            };
            reader
                .entity(*context)?
                .parts
                .iter()
                .any(|(kind, _)| kind.ends_with("_CONTEXT"))
                .then_some(fields)
        }
        fn relationship_fields<'a>(reader: &Reader<'_>, entity: &'a Entity) -> Option<&'a [Param]> {
            entity.part("REPRESENTATION_RELATIONSHIP").or_else(|| {
                let [(kind, fields)] = entity.parts.as_slice() else {
                    return None;
                };
                let links_representations = match fields.as_slice() {
                    [
                        Param::Str(_),
                        Param::Str(_) | Param::Unset,
                        Param::Ref(a),
                        Param::Ref(b),
                        ..,
                    ] => [a, b].into_iter().all(|id| {
                        reader
                            .entity(*id)
                            .and_then(|entity| representation_layout(reader, entity))
                            .is_some()
                    }),
                    _ => false,
                };
                (kind.contains("REPRESENTATION_RELATIONSHIP")
                    || kind == "MECHANICAL_DESIGN_AND_DRAUGHTING_RELATIONSHIP"
                    || links_representations)
                    .then_some(fields.as_slice())
            })
        }
        fn carried_representations(entity: &Entity) -> impl Iterator<Item = u64> + '_ {
            [
                "PROPERTY_DEFINITION_REPRESENTATION",
                "SHAPE_DEFINITION_REPRESENTATION",
                "DIMENSIONAL_CHARACTERISTIC_REPRESENTATION",
            ]
            .into_iter()
            .filter_map(|kind| reference(entity.part(kind)?.get(1)))
        }
        let representation_uses_member = |entity: &Entity, member| {
            matches!(representation_layout(reader, entity), Some([_, Param::List(items), ..])
                if items.contains(&Param::Ref(member)))
        };
        let unchecked_content = |entity: &Entity| {
            if Reader::graphic_callout(entity).is_some()
                || entity.parts.iter().any(|(kind, _)| {
                    kind.starts_with("ANNOTATION_")
                        || kind.ends_with("_ANNOTATION_OCCURRENCE")
                        || kind.starts_with("TEXT_LITERAL")
                        || matches!(
                            kind.as_str(),
                            "GEOMETRIC_CURVE_SET"
                                | "POLYLINE"
                                | "INTEGER_REPRESENTATION_ITEM"
                                | "REAL_REPRESENTATION_ITEM"
                                | "VALUE_REPRESENTATION_ITEM"
                        )
                })
            {
                return true;
            }
            let mut stack: Vec<_> = entity.parts.iter().flat_map(|(_, params)| params).collect();
            while let Some(param) = stack.pop() {
                match param {
                    Param::Str(raw) if decode(raw).is_none_or(|text| self.stale_text(&text)) => {
                        return true;
                    }
                    value => {
                        if let Some(params) = value.inner() {
                            stack.extend(params);
                        }
                    }
                }
            }
            false
        };
        #[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
        enum Visit {
            Referenced,
            Dependent,
            Representation,
        }
        let mut pending: Vec<_> = attached
            .iter()
            .map(|&id| (id, Visit::Dependent, None))
            .collect();
        let mut seen = BTreeSet::new();
        let mut presentation = None;
        while let Some((id, visit, association)) = pending.pop() {
            if id == replacement || !seen.insert((id, visit)) {
                continue;
            }
            let Some(entity) = reader.entity(id) else {
                return Err(refuse(id, "missing entity"));
            };
            let shared = shared_representation(entity);
            let context = shared || shared_context(entity);
            let kind = entity.type_name();
            let layout = representation_layout(reader, entity);
            let representation = visit == Visit::Representation || shared || layout.is_some();
            if representation
                && !(entity.parts.len() == 1
                    && matches!(
                        kind,
                        "REPRESENTATION"
                            | "ADVANCED_BREP_SHAPE_REPRESENTATION"
                            | "DEFINITIONAL_REPRESENTATION"
                            | "DRAUGHTING_MODEL"
                            | "EDGE_BASED_WIREFRAME_SHAPE_REPRESENTATION"
                            | "FACETED_BREP_SHAPE_REPRESENTATION"
                            | "MANIFOLD_SURFACE_SHAPE_REPRESENTATION"
                            | "SHAPE_DIMENSION_REPRESENTATION"
                            | "SHAPE_REPRESENTATION"
                            | "SHAPE_REPRESENTATION_WITH_PARAMETERS"
                            | "SURFACE_TEXTURE_REPRESENTATION"
                    ))
            {
                return Err(refuse(id, kind));
            }
            if context && visit == Visit::Referenced {
                continue;
            }
            let association = if entity.part("DRAUGHTING_MODEL_ITEM_ASSOCIATION").is_some() {
                presentation.get_or_insert(id);
                Some(id)
            } else {
                association
            };
            let stale_measure = reader.length_fields(id).is_some_and(|(_, value, unit)| {
                let length_type = matches!(value, Param::Typed(typed)
                    if matches!(typed.0.as_str(), "LENGTH_MEASURE" | "NON_NEGATIVE_LENGTH_MEASURE" | "POSITIVE_LENGTH_MEASURE"));
                let length_unit = reference(Some(unit)).and_then(|unit| reader.entity(unit))
                    .is_some_and(|entity| entity.part("LENGTH_UNIT").is_some());
                (length_type || length_unit)
                    && reader.length(id).is_none_or(|(_, mm)| self.matches_old(&mm))
            });
            if stale_measure || unchecked_content(entity) {
                return Err(if let Some(association) = association {
                    let error = refuse(association, "DRAUGHTING_MODEL_ITEM_ASSOCIATION");
                    patch_refusal(format!("{} through #{id} ({kind})", error.detail))
                } else {
                    refuse(id, kind)
                });
            }
            if visit != Visit::Referenced {
                pending.extend(
                    reader
                        .sharing
                        .get(&id)
                        .into_iter()
                        .flatten()
                        .filter(|&&user_id| {
                            let user = &reader.g[&user_id];
                            if matches!(kind, "DATUM_REFERENCE" | "DATUM_SYSTEM")
                                && !attached.contains(&user_id)
                                && candidate(user_id, user)
                                    .is_some_and(|item| matches!(item.kind, PmiKind::Tolerance(_)))
                            {
                                return false;
                            }
                            let reached =
                                if carried_representations(user).any(|target| target == id) {
                                    visit == Visit::Representation
                                } else {
                                    !context || relationship_fields(reader, user).is_some()
                                };
                            user.part("CHARACTERIZED_ITEM_WITHIN_REPRESENTATION")
                                .is_none()
                                && !representation_uses_member(user, id)
                                && reached
                        })
                        .map(|&user| (user, Visit::Dependent, association)),
                );
            }
            if representation && (visit == Visit::Representation || !context) {
                let mut items = reference_list(layout.and_then(|fields| fields.get(1)))
                    .ok_or_else(|| refuse(id, kind))?;
                let mut nested = BTreeSet::new();
                while let Some(item) = items.pop() {
                    if !nested.insert(item) {
                        continue;
                    }
                    let record = reader
                        .entity(item)
                        .ok_or_else(|| refuse(item, "missing entity"))?;
                    if unchecked_content(record) {
                        return Err(refuse(item, record.type_name()));
                    }
                    if reader.length_fields(item).is_some() {
                        pending.push((item, Visit::Dependent, association));
                    } else if record.part("COMPOUND_REPRESENTATION_ITEM").is_some() {
                        for (_, params) in &record.parts {
                            collect_references(params, &mut items);
                        }
                    } else if !record.parts.iter().any(|(kind, _)| {
                        matches!(
                            kind.as_str(),
                            "ADVANCED_FACE"
                                | "AXIS2_PLACEMENT_2D"
                                | "AXIS2_PLACEMENT_3D"
                                | "BOOLEAN_REPRESENTATION_ITEM"
                                | "BREP_WITH_VOIDS"
                                | "CAMERA_MODEL_D3"
                                | "CARTESIAN_POINT"
                                | "DESCRIPTIVE_REPRESENTATION_ITEM"
                                | "DIRECTION"
                                | "FACE_SURFACE"
                                | "FACETED_BREP"
                                | "LOGICAL_REPRESENTATION_ITEM"
                                | "MANIFOLD_SOLID_BREP"
                                | "SHELL_BASED_SURFACE_MODEL"
                        )
                    }) {
                        return Err(refuse(item, record.type_name()));
                    } else if !shared {
                        pending.push((item, Visit::Referenced, association));
                    }
                    pending.extend(
                        reader
                            .sharing_at(item, "PROPERTY_DEFINITION", 2)
                            .into_iter()
                            .map(|(user, _)| (user, Visit::Dependent, association)),
                    );
                    for (user, fields) in
                        reader.sharing_at(item, "CHARACTERIZED_ITEM_WITHIN_REPRESENTATION", 2)
                    {
                        match fields.get(3) {
                            Some(Param::Ref(scope)) if *scope == id => {
                                pending.push((user, Visit::Dependent, association));
                            }
                            Some(Param::Ref(_)) => {}
                            _ => {
                                return Err(refuse(
                                    user,
                                    "CHARACTERIZED_ITEM_WITHIN_REPRESENTATION",
                                ));
                            }
                        }
                    }
                }
                continue;
            }
            if context {
                continue;
            }
            let mut representations = Vec::new();
            if let Some(fields) = relationship_fields(reader, entity) {
                let simple = entity.parts.len() == 1;
                for (part, parameters) in &entity.parts {
                    match part.as_str() {
                        "REPRESENTATION_RELATIONSHIP" => {}
                        "MECHANICAL_DESIGN_AND_DRAUGHTING_RELATIONSHIP" if simple => {}
                        "SHAPE_REPRESENTATION_RELATIONSHIP" if simple || parameters.is_empty() => {}
                        "REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION"
                            if simple || matches!(parameters.as_slice(), [Param::Ref(_)]) => {}
                        _ => return Err(refuse(id, part)),
                    }
                }
                match fields {
                    [_, _, Param::Ref(a), Param::Ref(b)]
                        if !simple || kind != "REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION" =>
                    {
                        representations.extend([*a, *b]);
                    }
                    [_, _, Param::Ref(a), Param::Ref(b), Param::Ref(_)]
                        if simple && kind == "REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION" =>
                    {
                        representations.extend([*a, *b]);
                    }
                    _ => return Err(refuse(id, kind)),
                }
            }
            representations.extend(carried_representations(entity));
            let mut references = Vec::new();
            for (_, params) in &entity.parts {
                collect_references(params, &mut references);
            }
            for target in references {
                let next = if representations.contains(&target) {
                    Visit::Representation
                } else if attached.contains(&target) {
                    Visit::Dependent
                } else if reader.entity(target).is_some_and(|record| {
                    reader.aspect_params(target).is_some() || candidate(target, record).is_some()
                }) {
                    continue;
                } else if reader.length_fields(target).is_some() {
                    Visit::Dependent
                } else {
                    Visit::Referenced
                };
                pending.push((target, next, association));
            }
        }
        if let Some(id) = presentation {
            return Err(refuse(id, "DRAUGHTING_MODEL_ITEM_ASSOCIATION"));
        }
        Ok(())
    }
}

/// Edits the PMI of a STEP file in its own records, keeping every other
/// record as it was written: the assembly, colours, other annotations and
/// records this reader does not know. No edits give back the same bytes.
///
/// A tolerance value is a new length measure under a fresh number. The patch
/// refuses when a dependent record could retain the old meaning or when the
/// edited file fails read-back.
pub fn patch_step_pmi(bytes: &[u8], edit: Option<&PmiEdit>) -> Result<Vec<u8>, Refusal> {
    use patch::Records;
    let Some(PmiEdit::ToleranceValue { source, value }) = edit else {
        return Ok(bytes.to_vec());
    };
    let records = Records::parse(bytes)?;
    let graph = parse(bytes).map_err(|refusal| patch_refusal(format!("{refusal:?}")))?;
    let graph = marked(graph);
    let reader = Reader::new(&graph);
    let root: u64 = source
        .strip_prefix('#')
        .and_then(|id| id.parse().ok())
        .ok_or_else(|| patch_refusal(format!("{source}: expected a source entity number")))?;
    let owners = reader.owner_shapes(root);
    let owner = owners
        .first()
        .copied()
        .filter(|_| owners.len() == 1)
        .ok_or_else(|| patch_refusal(format!("{source}: no item on one part was read")))?;
    let product = reader
        .entity(owner)
        .and_then(|shape| shape.part("PRODUCT_DEFINITION_SHAPE"))
        .and_then(|shape| reference(shape.get(2)))
        .filter(|id| reader.has(*id, "PRODUCT_DEFINITION"))
        .ok_or_else(|| patch_refusal(format!("{source}: no item on one part was read")))?;
    let scoped = |reader: &Reader<'_>| {
        read_items(
            reader,
            reader
                .g
                .iter()
                .filter_map(|(&id, entity)| candidate(id, entity))
                .filter(|item| {
                    let owners = reader.owner_shapes(item.id);
                    owners.len() == 1 && owners.contains(&owner)
                }),
        )
        .report(reader, Some((product, owner)))
    };
    let mut expected = scoped(&reader);
    let (item, _) = expected
        .sources
        .iter()
        .find(|(_, id)| *id == source)
        .ok_or_else(|| patch_refusal(format!("{source}: no such item was read")))?;
    let changed = expected
        .pmi
        .items
        .iter_mut()
        .find(|found| &found.id == item)
        .expect("read parts have an item for each source");
    let ItemKind::Tolerance(tolerance) = &mut changed.kind else {
        return Err(patch_refusal(format!(
            "{item}: only a geometric tolerance's value is patched"
        )));
    };
    if *value <= Rational::zero() {
        return Err(patch_refusal(format!(
            "{item}: the value must be more than zero"
        )));
    }
    let refuse_dependency = |id: u64| {
        let kind = graph.get(&id).map_or("unknown", Entity::type_name);
        patch_refusal(format!(
            "{item}: #{id} ({kind}) may still depend on the old value"
        ))
    };
    for &user in records.users(root) {
        let entity = graph.get(&user).ok_or_else(|| refuse_dependency(user))?;
        let fields = entity.parts[0].1.as_slice();
        match (entity.parts.len(), entity.type_name()) {
            (1, "ID_ATTRIBUTE") if reference(fields.get(1)) == Some(root) => {}
            (1, "DRAUGHTING_MODEL_ITEM_ASSOCIATION") if reference(fields.get(2)) == Some(root) => {}
            (1, "TOLERANCE_ZONE") if reference_list(fields.get(4)).as_deref() == Some(&[root]) => {
                if let Some(&dependent) = records.users(user).first() {
                    return Err(refuse_dependency(dependent));
                }
            }
            _ => return Err(refuse_dependency(user)),
        }
    }
    let entity = &graph[&root];
    let base = entity
        .part("GEOMETRIC_TOLERANCE")
        .unwrap_or(entity.parts[0].1.as_slice());
    let magnitude = reference(base.get(2)).expect("a read tolerance has a value");
    if let Some(&user) = records.users(magnitude).iter().find(|&&user| user != root) {
        return Err(refuse_dependency(user));
    }
    let measure = &graph[&magnitude];
    let (true, [select, Param::Ref(unit)]) = (
        measure.parts.len() == 1 && measure.type_name() == "LENGTH_MEASURE_WITH_UNIT",
        measure.parts[0].1.as_slice(),
    ) else {
        return Err(patch_refusal(format!(
            "{item}: its value #{magnitude} is not a plain length measure"
        )));
    };
    let (kind, _) = length_measure(select)
        .ok_or_else(|| patch_refusal(format!("{item}: its value #{magnitude} is not a length")))?;
    let scale = unit_millimetres(&graph, *unit, 0)
        .map_err(|_| patch_refusal(format!("{item}: its value's unit is not known")))?;
    let splice = records
        .replace_owned_magnitude(root, magnitude, kind, &(value / &scale), *unit)
        .map_err(|error| patch_refusal(format!("{item}: {}", error.detail)))?;
    let dependencies = EditedTolerance {
        root,
        owner,
        name: item.clone(),
        faces: tolerance.features.iter().flatten().cloned().collect(),
        old_mm: tolerance.value.clone(),
        accuracy_mm: reader.distance_accuracy(owner),
        mm_per_unit: scale,
        declared_units: graph
            .iter()
            .filter_map(|(&id, entity)| {
                let name = string(entity.part("CONVERSION_BASED_UNIT")?.first())?;
                Some((name.to_lowercase(), unit_millimetres(&graph, id, 0).ok()?))
            })
            .collect(),
    };
    tolerance.value = value.clone();
    let out = records.apply(&splice);
    let changed_graph = parse(&out).map_err(|refusal| patch_refusal(format!("{refusal:?}")))?;
    let changed_graph = marked(changed_graph);
    let changed_reader = Reader::new(&changed_graph);
    let changed_scoped = scoped(&changed_reader);
    dependencies.check_dependencies(&changed_reader, &changed_scoped, splice.fresh)?;
    let before = read_pmi(&reader);
    let after = read_pmi(&changed_reader);
    if changed_scoped != expected
        || before.pmi.views != after.pmi.views
        || before.graphics != after.graphics
        || before.skipped != after.skipped
    {
        return Err(patch_refusal(
            "the patched file does not read back as the edited PMI",
        ));
    }
    let patched = Records::parse(&out)?;
    for record in records.all() {
        if !splice.touches(record.id) && patched.text(record.id) != records.text(record.id) {
            return Err(patch_refusal(format!(
                "#{}: an untouched record changed",
                record.id
            )));
        }
    }
    Ok(out)
}

#[cfg(test)]
thread_local! {
    static PLANE_LOOKUPS: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
    static FINISH_PROBES: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
}

#[cfg(test)]
fn count_plane_lookup() {
    PLANE_LOOKUPS.with(|visits| visits.set(visits.get() + 1));
}

#[cfg(test)]
fn count_finish_probe() {
    FINISH_PROBES.with(|probes| probes.set(probes.get() + 1));
}

#[cfg(test)]
mod tests {
    use super::decode;

    #[test]
    fn shared_view_import_bounds_plane_lookup_work() {
        use super::{PLANE_LOOKUPS, read_step_pmi};
        use std::fmt::Write;

        let source = include_str!("../../catallax-step/tests/fixtures/graphical-only-pmi.step")
            .replace("#39", "#9000");
        let count = 128;
        let mut models = String::new();
        for i in 0..count {
            let model = 100 + 2 * i;
            writeln!(models, "#{model}=DRAUGHTING_MODEL('Top',(#38,#49),#9);").unwrap();
            writeln!(
                models,
                "#{}=MECHANICAL_DESIGN_AND_DRAUGHTING_RELATIONSHIP('','',#{model},#9000);",
                model + 1
            )
            .unwrap();
        }
        let input = source.replacen("ENDSEC;\nEND-ISO", &format!("{models}ENDSEC;\nEND-ISO"), 1);
        PLANE_LOOKUPS.with(|visits| visits.set(0));
        let imported = read_step_pmi(input.as_bytes()).unwrap();
        let visits = PLANE_LOOKUPS.with(std::cell::Cell::get);
        assert_eq!(imported.graphics.len(), 1);
        assert_eq!(imported.graphics[0].views.len(), count + 1);
        assert!(
            visits <= 4 * (count + 1),
            "{visits} plane lookups for {} views",
            count + 1
        );
    }

    #[test]
    fn legacy_finish_matching_stays_linear() {
        use super::{FINISH_PROBES, read_step_pmi};
        use catallax_numbers::{Decider, Rational};
        use catallax_shapes::{Pose, RVector3, Rotation};
        use catallax_step::pmi::{Item, ItemKind, Pmi, Process, SurfaceTexture};
        use catallax_step::{StepOptions, write_step_with_pmi};
        use catallax_topology::{Model, block};
        use std::collections::BTreeMap;

        // Seven blocks apart in one body, with a finish on each of the 42 faces.
        let q = |value: i64| Rational::from_i64(value);
        let mut model = Model::new();
        let mut dec = Decider::default();
        let mut lumps = Vec::new();
        for i in 0..7 {
            let pose =
                Pose::from_rational(Rotation::identity(), RVector3::new(q(20 * i), q(0), q(0)));
            let body = block(&mut model, [q(10), q(10), q(10)], &pose).unwrap();
            lumps.push(body);
        }
        let mut joined = model.body(lumps[0]).clone();
        for body in &lumps[1..] {
            joined.lumps.extend(&model.body(*body).lumps);
        }
        let body = model.add_body(joined);
        let faces = model.faces_of_body(body);
        let count = faces.len();
        assert_eq!(count, 42);
        let pmi = Pmi {
            items: faces
                .iter()
                .enumerate()
                .map(|(i, face)| Item {
                    id: format!("Finish {i}"),
                    kind: ItemKind::Texture(SurfaceTexture {
                        parameter: "Ra".into(),
                        value: Rational::from_ratio(16, 10).unwrap(),
                        process: Process::Removal,
                        feature: vec![*face],
                    }),
                })
                .collect(),
            ..Pmi::default()
        };
        let mut output = Vec::new();
        write_step_with_pmi(
            &model,
            body,
            &StepOptions::default(),
            &pmi,
            &mut dec,
            &mut output,
        )
        .unwrap();
        let file = String::from_utf8(output).unwrap();
        // The form written before finishes were linked to their items: no
        // semantic link, and the geometry link named for the finish.
        let records: BTreeMap<&str, &str> = file
            .lines()
            .filter_map(|line| line.split_once('='))
            .collect();
        let mut legacy = String::new();
        for line in file.lines() {
            if line.contains("'PMI representation to presentation link'") {
                continue;
            }
            match line.split_once("'PMI presentation to geometry link'") {
                Some((head, tail)) => {
                    let callout = tail.rsplit(',').next().unwrap().trim_end_matches(");");
                    let name = records[callout].split('\'').nth(1).unwrap();
                    legacy.push_str(&format!("{head}'{name}'{tail}\n"));
                }
                None => {
                    legacy.push_str(line);
                    legacy.push('\n');
                }
            }
        }
        assert_ne!(legacy, file);
        FINISH_PROBES.with(|probes| probes.set(0));
        let read = read_step_pmi(legacy.as_bytes()).unwrap();
        let probes = FINISH_PROBES.with(std::cell::Cell::get);
        assert!(read.skipped.is_empty(), "{:?}", read.skipped);
        assert!(read.graphics.is_empty(), "{:?}", read.graphics);
        assert_eq!(read.pmi.items.len(), count);
        assert!(
            (count..=2 * count).contains(&probes),
            "{probes} finish probes for {count} legacy callouts"
        );
    }

    #[test]
    fn strings_decode_their_control_directives() {
        for (encoded, decoded) in [
            ("plain", "plain"),
            (r"a\\b", r"a\b"),
            (r"\X2\00D8\X0\8 H7", "Ø8 H7"),
            (r"\X\D8", "Ø"),
            (r"\S\X", "Ø"),
            (r"\PA\\S\X", "Ø"),
            (r"\PB\\S\!", "Ą"),
            (r"\PC\\S\!", "Ħ"),
            (r"\PD\\S\b", "â"),
            (r"\PE\\S\*\S\U\S\b", "Њет"),
            (r"\PF\\S\G", "ا"),
            (r"\PG\\S\a", "α"),
            (r"\PH\\S\`", "א"),
            (r"\PI\\S\P", "Ğ"),
            (r"\PE\\S\*\X\D8\PA\\S\X", "ЊØØ"),
            (r"\X4\0001F600\X0\", "😀"),
            (r"\X2\0041D83DDE000042\X0\", "A😀B"),
        ] {
            assert_eq!(decode(encoded).as_deref(), Some(decoded));
        }
        assert_eq!(decode(r"\PF\\S\!"), None);
        assert_eq!(decode(r"\X2\D83D0041\X0\"), None);
        assert_eq!(decode(r"\X2\DE00\X0\"), None);
        assert_eq!(decode(r"\X2\D83D\X0\"), None);
    }
}
