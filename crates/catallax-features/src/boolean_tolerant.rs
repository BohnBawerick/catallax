//! A Boolean of a body with tolerant entities against an exact tool.
//!
//! Checkpoint 2 decisions, section 4.5: "Tolerant entities never reach the
//! exact intersector" and "Any decision with a tolerant participant is
//! 'distance against the sum of tolerances'". See RECIPE.md section 4.4
//! for supported recipe inputs and tracing limits.
//!
//! # The rule
//!
//! 1. Nothing fitted is fitted again. A face that is kept keeps its
//!    surface. An edge that is kept keeps its curve, and an edge the tool
//!    cuts becomes pieces of the same curve over parts of its range. Each
//!    keeps the u/v curve the source retained for it on each face.
//! 2. What is new is solved on the definitions. A new vertex on an old edge
//!    is the point that edge's two faces and the tool's face share, next to
//!    where the edge's own curve goes through the tool face's surface. A
//!    new edge is the curve an old face's surface and a tool face's surface
//!    share: a line or a circle where it is one, and otherwise a curve
//!    walked on the two surfaces themselves and fitted once. A rolling
//!    ball's face between planes and cylinders is a cylinder or a torus, so
//!    its surface is its definition.
//! 3. Classification uses whole-range bounds on the operand edges' face
//!    copies and rule T1's floor. It reuses a recorded proof or runs the
//!    edge prover on read, to the prover's tight bound, so that the margin
//!    is the gap that is there. An edge that comes within the margin of a face
//!    of the other body without going through it, that goes through within
//!    the margin of that face's boundary, or that goes through at too flat
//!    an angle to place the crossing, refuses by name.
//! 4. Admission measures the result under the source body's cap (rules T4
//!    and T7). It certifies new and changed edge copies over their full
//!    ranges. An edge the edit leaves as it is carries its proof: the
//!    certificate the source held, or the bound the operand was read with
//!    where that bound is over the floor. So an edge the source stored from
//!    samples is published with the gap proved for it, and no stored
//!    tolerance stands on samples alone once a Boolean has read its edge.
//!    A new vertex takes the tolerance that admission measures from the
//!    ends of the edges meeting there.
//!
//! # How it is built
//!
//! OpenCASCADE's Boolean reaches its decisions as interferences of vertex,
//! edge and face pairs, each a distance against a sum of tolerances
//! (`BOPAlgo_PaveFiller`), builds section edges on the faces' surfaces
//! (`IntTools_FaceFace`) and splits the faces with them
//! (`BOPAlgo_BuilderFace`). This follows that outline. It differs in what it
//! refuses: OpenCASCADE absorbs a near miss into a larger tolerance, and
//! here a near miss refuses, because rule T2's cap for own geometry is
//! 1e-5 mm.
//!
//! - Both bodies are read as tables of edges and faces (`operand`). A
//!   face that goes all the way round a cylinder is one physical face,
//!   whatever rulings its charts are cut along: a ruling is a boundary of a
//!   chart and no edge of the body. Every decision below, up to the
//!   regions, is made on the physical faces and their real rims, with no
//!   ruling present.
//! - A face of the tool that lies in a plane face of the target, with its
//!   whole boundary inside that face, is a contact (`section::contacts`):
//!   a boss that stands on a face, or a cut that starts flush with one. The
//!   tool's face is not in the result, and where the tool takes that part
//!   of the target's face away, its boundary becomes a hole of the face.
//! - Each physical boundary edge is read against the other body's faces for
//!   the points where it goes through (`section::crossings`). The signed
//!   distance to a plane, a cylinder or a torus changes by
//!   at most one per millimetre, so a piece of an edge whose middle is
//!   farther from the surface than the piece reaches is clear of it.
//! - The crossings of two faces are the ends of the curves the faces share
//!   (`section::physical_traces`). The tracer pairs straight sections'
//!   ends directly when it can. Otherwise it follows the two signed
//!   distances.
//! - A closed curve inside two faces crosses no edge. Pairs of faces that
//!   can share one are read for it (`section::unseen`): a plane with a
//!   cylinder's face that goes all the way round, by the one curve the two
//!   surfaces share, and a torus with anything or two curved faces, by a
//!   search of the box they share.
//! - Only then is a face that goes all the way round cut in two along a
//!   second ruling, so that no part of the result uses an edge twice. The
//!   rim crossings go onto the pieces of their rims, and each traced curve
//!   is cut where it passes a ruling and put in the charts that hold its
//!   pieces (`section::chords`). No ruling is read against a face, and
//!   nothing is found at this step.
//! - Each face is cut along its curves into regions, and a region is inside
//!   or outside the other body by the side of the other body's face its
//!   curve leaves it on (`regions`). A region no curve bounds takes the
//!   side of a neighbour across an uncut edge, and a part with no curve at
//!   all is placed by counting a ray's crossings.
//! - The kept regions are assembled as a model, embedded and admitted. The
//!   embedding is given the parameters of every piece of an old edge and
//!   the u/v curves the source retained, and the u/v curves of new edges on
//!   cylinders and tori, which are fitted here in binary64.
//!
//! # What is built, and what refuses
//!
//! Construction refusals:
//!
//! | Case | Refusal |
//! |---|---|
//! | an edge within tolerance of a face of the other body without a clean crossing, two faces that touch, two faces in one plane whose boundaries cross, or an unresolved shallow plane-cylinder pair | `boolean.tolerant-contact` |
//! | a tool that reaches a face on a fitted spline carrier | `boolean.tolerant-fitted-face` |
//! | crossings that do not pair into shared curves, or a cut face that does not close | `boolean.tolerant-section` |
//! | a shared curve with no fit within its bound | `boolean.tolerant-fit` |
//! | an exact tool edge that would require a fit | `boolean.tolerant-tool-fit` |
//! | a part of either body that the other's boundary does not reach and that no ray places | `boolean.tolerant-side` |
//! | a cone or sphere face | `boolean.tolerant-carrier` |
//! | a face that goes all the way round a torus, or round a cylinder with more than one boundary at an end; a rim crossed within tolerance of a chart vertex without being crossed at it, or a shared curve that passes a chart ruling within tolerance of its own end | `boolean.tolerant-seam` |
//! | an edge curve other than a line, circle or spline | `boolean.tolerant-curve` |
//! | a face without a boundary or usable normal | `boolean.tolerant-face` |
//! | a non-finite coordinate or parameter, or a body pair with no finite positive extent | `boolean.tolerant-range` |
//! | a result of several shells: a void, or separate pieces | `boolean.tolerant-shells` |
//! | a result with no material | `boolean.tolerant-empty` |
//!
//! Tool embedding and numerical admission can also return their own
//! refusals.
//!
//! Every position here is a binary64 proposal, as in the native rolling-ball
//! strips. Admission is the authority for every incidence. The decisions
//! that admission does not see, which entities cross and which side a
//! region is on, are the ones rule 3 guards.

use std::collections::{BTreeMap, BTreeSet};

use catallax_numbers::{Ball, Decider, Rational, Refusal};
use catallax_recipe::{BooleanKind, Origin};
use catallax_shapes::{Point3, PointDef, Surface};
use catallax_topology::{
    Body, BodyId, BodyKind, Coedge, Edge, EdgeId, Face, Loop, Lump, Model, Sense, Shell, Vertex,
    numerical::{NumericalBody, NumericalDefinition, NumericalNativeTrim, tolerance},
};

pub(crate) mod blend;
pub(crate) mod finite;
mod geometry;
mod operand;
mod regions;
mod result;
mod section;
pub mod stock;

use crate::numerical_embedding::{CarriedUse, Handover, definition_from_handover};
use geometry::{FLATTEST, Meeting, Path, V, distance, meetings, unit};
use operand::{ChartJoins, Operand, Place};
use regions::{Cuts, Rail, Region};
use stock::Stock;

const CHART_JOIN: f64 = 1e-9;

fn refuse(code: &'static str, detail: impl Into<String>) -> Refusal {
    Refusal::new(code, detail)
}

/// Which of the two bodies.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Debug)]
enum Side {
    Target = 0,
    Tool = 1,
}

impl Side {
    fn other(self) -> Self {
        [Self::Tool, Self::Target][self as usize]
    }
}

/// The lengths the decisions are taken against.
struct Settings {
    /// Rule T1's floor in the source body's frame, in millimetres.
    floor: f64,
    /// How far a crossing on a tolerant edge may lie from the curve its two
    /// faces share.
    reach: f64,
    /// The size of the two bodies together.
    size: f64,
    /// Rule T2's fit target, which the chart inverses are taken at.
    tolerance: Rational,
    /// Rule T2's fit target in millimetres.
    target: f64,
    /// Whether the edges' tolerances are the stored measurements of the
    /// body, not proofs made for this Boolean.
    measured: bool,
}

impl Settings {
    /// Which edges between two charts are no edges of the body.
    fn joins(&self) -> ChartJoins {
        if self.measured {
            ChartJoins::Seams
        } else {
            ChartJoins::CylinderRulings
        }
    }

    /// What a fitted curve two faces share may stray from the curve it
    /// samples.
    ///
    /// A quarter of the fit target, as the embedding fits, where both faces
    /// are planes or have a binary64 reading of their chart: the curve's
    /// u/v copies are then fitted here to the same bound. On any other face
    /// the embedding fits the u/v copy, and it takes a point of an edge for
    /// a point of its face only within a sixty-fourth of the target, so the
    /// curve keeps to half of that.
    fn fit(&self, operands: [&Operand; 2], faces: [usize; 2]) -> f64 {
        if operands[0].read_fast(faces[0]) && operands[1].read_fast(faces[1]) {
            self.target / 4.0
        } else {
            self.target / 128.0
        }
    }
}

/// The vertices of both bodies, the target's first, then the ones made
/// where the boundaries cross.
struct Vertices {
    points: Vec<V>,
    exact: Vec<[Rational; 3]>,
    keys: Vec<Option<String>>,
    tool_starts: usize,
    made_start: usize,
}

impl Vertices {
    fn of(&self, side: Side, index: usize) -> usize {
        match side {
            Side::Target => index,
            Side::Tool => self.tool_starts + index,
        }
    }

    fn add(&mut self, point: V) -> usize {
        self.points.push(point);
        // A coordinate that is not finite is refused before anything is
        // built from the table.
        self.exact.push(
            point.map(|value| Rational::from_f64_exact(value).unwrap_or_else(Rational::zero)),
        );
        self.keys.push(None);
        self.points.len() - 1
    }

    fn position(&self, index: usize) -> &[Rational; 3] {
        &self.exact[index]
    }
}

/// The result and the origins of its faces by their keys.
pub(crate) struct Built {
    pub body: NumericalBody,
    pub origins: BTreeMap<String, Vec<Origin>>,
}

/// One closed shell of the tool as a definition, with the origins of its
/// faces by their keys.
pub(crate) struct ToolShell {
    pub definition: NumericalDefinition,
    pub native_trims: Vec<NumericalNativeTrim>,
    pub origins: BTreeMap<String, Vec<Origin>>,
}

/// Whether a point is inside a body: the crossings of a ray from it with the
/// body's faces, counted. A ray that meets a face within tolerance of its
/// boundary, or runs along one, is given up for the next.
fn contains(
    operand: &Operand,
    point: V,
    settings: &Settings,
    dec: &mut Decider,
) -> Result<bool, Refusal> {
    // Directions with no simple relation to the axes or to each other.
    const RAYS: [V; 4] = [
        [0.537_7, 0.291_3, 0.791_1],
        [-0.301_9, 0.863_1, 0.404_9],
        [0.713_9, -0.604_2, 0.353_6],
        [-0.433_8, -0.250_1, -0.865_6],
    ];
    let faces: Vec<_> = operand
        .physical_faces()
        .map(|face| (face, operand.physical_bounds(face)))
        .collect();
    let mut bounds = [[f64::INFINITY; 3], [f64::NEG_INFINITY; 3]];
    for (_, [low, high]) in &faces {
        for axis in 0..3 {
            bounds[0][axis] = bounds[0][axis].min(low[axis]);
            bounds[1][axis] = bounds[1][axis].max(high[axis]);
        }
    }
    'rays: for ray in RAYS {
        let direction = unit(ray).expect("a ray direction");
        let path = Path::Line {
            origin: point,
            direction,
        };
        let exit = (0..3)
            .map(|axis| {
                let positive = direction[axis] > 0.0;
                let end = bounds[usize::from(positive)][axis];
                let padding = settings.floor.copysign(direction[axis]);
                ((end - point[axis] + padding) / direction[axis]).next_up()
            })
            .fold(f64::INFINITY, f64::min);
        let length = (4.0 * settings.size).max(exit);
        if !length.is_finite() {
            return Err(refuse(
                "boolean.tolerant-range",
                "the containment ray has no finite end",
            ));
        }
        let mut count = 0usize;
        let far = geometry::add(point, geometry::mul(direction, length));
        let ray_box = [
            std::array::from_fn(|axis| point[axis].min(far[axis]) - settings.floor),
            std::array::from_fn(|axis| point[axis].max(far[axis]) + settings.floor),
        ];
        for &(face, bounds) in &faces {
            let operand_face = &operand.faces[face];
            if section::boxes_apart(&ray_box, &bounds) {
                continue;
            }
            // A ray that comes to the box of a fitted face is given up.
            let Some(implicit) = &operand_face.implicit else {
                continue 'rays;
            };
            let met = meetings(
                &path,
                [0.0, length],
                implicit,
                settings.floor,
                FLATTEST,
                dec,
            )?;
            for meeting in met {
                let at = match meeting {
                    Meeting::Through { at } => at,
                    Meeting::Along { from, to } => 0.5 * (from + to),
                };
                let place = operand.physical_place(
                    face,
                    path.point(at),
                    settings.floor,
                    &settings.tolerance,
                    dec,
                )?;
                match (meeting, place) {
                    (_, Place::Outside) => {}
                    (Meeting::Through { .. }, Place::Inside) => count += 1,
                    _ => continue 'rays,
                }
            }
        }
        return Ok(count % 2 == 1);
    }
    Err(refuse(
        "boolean.tolerant-side",
        "no ray from a part the other body's boundary does not reach crosses that body cleanly",
    ))
}

/// Fitted faces of the source whose sections with the tool a certified
/// finite record supplies, by key: the tool edges that go through them,
/// with the tool edge's key, the face's key and the point.
pub(crate) struct CertifiedSections {
    pub faces: BTreeSet<String>,
    /// The least radius of curvature a walk on those faces assumes: the
    /// rolling radius, or 1 mm where no rolling face is certified.
    pub radius: f64,
    pub crossings: Vec<(String, String, [f64; 3])>,
    /// How many clipped arcs each rolling face's certified band has inside
    /// each tool face, by the face's key and the tool face's key.
    pub arcs: Vec<(String, String, usize)>,
}

/// The Boolean of `source` with the tool's shells. `key` names the new
/// entities, and `origins` gives the origins of a face of the source by its
/// key. `certified` holds the finite sections of fitted faces the tool may
/// reach.
///
/// A body Catallax fitted itself has its edges proved, as rules 3 and 4 say.
/// An imported body was measured once when it was opened, and a cone or a
/// sphere has no edge proof here: such a pair is cut on the stored
/// tolerances ([`measured`]).
pub(crate) fn boolean(
    source: &NumericalBody,
    tool: &[ToolShell],
    kind: BooleanKind,
    key: &str,
    origins: &dyn Fn(&str) -> Vec<Origin>,
    certified: Option<&CertifiedSections>,
    dec: &mut Decider,
) -> Result<Built, Refusal> {
    let unproved = |definition: &NumericalDefinition| {
        definition
            .faces
            .iter()
            .any(|face| matches!(face.surface, Surface::Cone(_) | Surface::Sphere(_)))
    };
    let stock = Stock::from(source);
    if source.options().vertex_tolerance_mm.is_some()
        || unproved(source.definition())
        || tool.iter().any(|shell| unproved(&shell.definition))
    {
        return measured(&stock, tool, kind, key, origins, dec);
    }
    match combine(
        &stock,
        Some(source),
        tool,
        kind,
        key,
        origins,
        certified,
        None,
        None,
        dec,
    )? {
        Combined::Built(built) => Ok(built),
        _ => unreachable!("the tool is not a round one"),
    }
}

/// Where a round tool and a body meet, before the tool's seams are used.
pub(crate) struct Sections {
    /// Points where an edge of one goes through a face of the other.
    pub ends: Vec<V>,
    /// The curves on the tool's round faces.
    pub curves: Vec<Vec<V>>,
    /// The directions two curves leave the point of a cone of the tool in.
    /// They have to be in different charts of the cone.
    pub branches: Vec<[V; 2]>,
}

/// A round tool, whose seams can be anywhere round its axis.
pub(crate) struct Round<'a> {
    /// The tool with its seams turned by an angle.
    pub tool: &'a dyn Fn(f64) -> Result<ToolShell, Refusal>,
    /// How far the seams have to turn to be clear of what the bodies share.
    pub seam: &'a dyn Fn(&Sections) -> Option<f64>,
    /// Whether a face of the tool, by its key, is one that has nothing to cut.
    pub idle: &'a dyn Fn(&str) -> bool,
}

/// What [`combine`] comes to.
enum Combined {
    Built(Built),
    /// The tool's seams have to be turned by this angle first.
    Turned(f64),
    /// A face of the tool that was to have nothing to cut is in the result.
    Busy,
}

/// The Boolean with a round tool. `None` where an idle face of the tool
/// would be left in the result.
///
/// A seam is a line of the chart and no edge of the body, so where the two
/// bodies meet does not depend on it. The curves they share are found first,
/// and the seams are then put clear of every end of those curves and of every
/// point where one of them runs along a seam.
pub(crate) fn measured_round(
    stock: &Stock<'_>,
    round: &Round<'_>,
    kind: BooleanKind,
    key: &str,
    origins: &dyn Fn(&str) -> Vec<Origin>,
    dec: &mut Decider,
) -> Result<Option<Built>, Refusal> {
    let mut turn = None;
    loop {
        let tool = (round.tool)(turn.unwrap_or(0.0))?;
        match near_tool(
            stock,
            &[tool],
            Some((round, turn.is_some())),
            kind,
            key,
            origins,
            dec,
        )? {
            Combined::Built(built) => return Ok(Some(built)),
            Combined::Busy => return Ok(None),
            Combined::Turned(by) => turn = Some(by),
        }
    }
}

/// The Boolean of a body whose edges have stored, measured tolerances.
///
/// Every decision is taken against those tolerances. Only the faces that
/// reach the tool are read. The result is written straight into a
/// definition, and admission measures its edges once.
pub(crate) fn measured(
    stock: &Stock<'_>,
    tool: &[ToolShell],
    kind: BooleanKind,
    key: &str,
    origins: &dyn Fn(&str) -> Vec<Origin>,
    dec: &mut Decider,
) -> Result<Built, Refusal> {
    match near_tool(stock, tool, None, kind, key, origins, dec)? {
        Combined::Built(built) => Ok(built),
        _ => unreachable!("the tool is not a round one"),
    }
}

#[allow(clippy::too_many_arguments)]
fn near_tool(
    stock: &Stock<'_>,
    tool: &[ToolShell],
    round: Option<(&Round<'_>, bool)>,
    kind: BooleanKind,
    key: &str,
    origins: &dyn Fn(&str) -> Vec<Origin>,
    dec: &mut Decider,
) -> Result<Combined, Refusal> {
    let mut near = [[f64::INFINITY; 3], [f64::NEG_INFINITY; 3]];
    for shell in tool {
        for edge in &shell.definition.edges {
            dec.charge_work(1)?;
            let Some(path) = Path::read(&edge.curve, dec)? else {
                continue;
            };
            let range = edge.parameters.each_ref().map(Rational::to_f64_nearest);
            // Wider than any box the search puts round the same edge: that
            // of a closed run is over its whole turn.
            let slack = 0.1 + 0.1 * path.speed() * (range[1] - range[0]).abs();
            let [low, high] = section::path_box(&path, range, slack);
            for axis in 0..3 {
                near[0][axis] = near[0][axis].min(low[axis]);
                near[1][axis] = near[1][axis].max(high[axis]);
            }
        }
        // A tool's round face can stand out past its edges.
        if shell.definition.faces.iter().any(|face| {
            matches!(
                face.surface,
                Surface::Sphere(_) | Surface::Torus(_) | Surface::BSpline(_)
            )
        }) {
            near = [[f64::NEG_INFINITY; 3], [f64::INFINITY; 3]];
        }
    }
    match combine(
        stock,
        None,
        tool,
        kind,
        key,
        origins,
        None,
        Some(&near),
        round,
        dec,
    ) {
        // The side of a part the tool does not cross is read with a ray
        // through the whole body.
        Err(refusal) if refusal.code == "boolean.tolerant-side" => combine(
            stock, None, tool, kind, key, origins, None, None, round, dec,
        ),
        result => result,
    }
}

#[allow(clippy::too_many_arguments)]
fn combine(
    stock: &Stock<'_>,
    proved: Option<&NumericalBody>,
    tool: &[ToolShell],
    kind: BooleanKind,
    key: &str,
    origins: &dyn Fn(&str) -> Vec<Origin>,
    certified: Option<&CertifiedSections>,
    near: Option<&[V; 2]>,
    round: Option<(&Round<'_>, bool)>,
    dec: &mut Decider,
) -> Result<Combined, Refusal> {
    // The tool's shells as one table.
    let mut tool_definition = NumericalDefinition {
        name: String::new(),
        vertices: Vec::new(),
        edges: Vec::new(),
        faces: Vec::new(),
    };
    let mut tool_natives = Vec::new();
    let mut tool_origins: BTreeMap<&str, &Vec<Origin>> = BTreeMap::new();
    for shell in tool {
        dec.charge_work(
            (shell.definition.vertices.len()
                + shell.definition.edges.len()
                + shell.definition.faces.len()) as u64,
        )?;
        let (vertices, edges) = (tool_definition.vertices.len(), tool_definition.edges.len());
        tool_definition
            .vertices
            .extend(shell.definition.vertices.iter().cloned());
        for edge in &shell.definition.edges {
            let mut edge = edge.clone();
            edge.vertices = edge.vertices.map(|vertex| vertex + vertices);
            tool_definition.edges.push(edge);
        }
        for face in &shell.definition.faces {
            let mut face = face.clone();
            for trim in face.loops.iter_mut().flatten() {
                trim.edge += edges;
            }
            tool_definition.faces.push(face);
        }
        tool_natives.extend(shell.native_trims.iter().cloned());
        for (face, found) in &shell.origins {
            tool_origins.insert(face.as_str(), found);
        }
    }
    let floor = stock.floor_mm.to_f64_nearest();
    let fit = tolerance::own_fitted(&stock.floor_mm, None).target_mm;
    let bounds = match proved {
        Some(source) => {
            let bounds = Ball::with_series_reciprocals(|| source.boolean_edge_bounds(dec))?;
            // New edges on certified sections are long fitted curves on
            // fitted faces; their proofs start each cell near the depth its
            // neighbour needed.
            Some(if certified.is_some() {
                bounds.sectioned()
            } else {
                bounds
            })
        }
        None => None,
    };
    let (mut target, tool) = if let Some((source, bounds)) = proved.zip(bounds.as_ref()) {
        let tool_bounds = Ball::with_series_reciprocals(|| {
            catallax_topology::numerical::boolean_operand_bounds(
                &tool_definition,
                &tool_natives,
                &source.tolerances().cap_mm,
                dec,
            )
        })?;
        (
            Operand::read(
                stock.definition,
                stock.native_trims,
                &|key| bounds.as_map()[key].to_f64_nearest().next_up(),
                ChartJoins::CylinderRulings,
                dec,
            )?,
            Operand::read(
                &tool_definition,
                &tool_natives,
                &|key| tool_bounds[key].to_f64_nearest().next_up(),
                ChartJoins::CylinderRulings,
                dec,
            )?,
        )
    } else {
        // An embedded tool's fitted edges are within the fit target, and its
        // lines and circles are exact.
        let fitted: BTreeSet<&str> = tool_definition
            .edges
            .iter()
            .filter(|edge| matches!(edge.curve, catallax_shapes::Curve::BSpline(_)))
            .map(|edge| edge.key.as_str())
            .collect();
        let target = fit.to_f64_nearest();
        (
            Operand::read_near(
                stock.definition,
                stock.native_trims,
                &|key| stock.edge_tolerance(key),
                ChartJoins::Seams,
                near,
                dec,
            )?,
            Operand::read_near(
                &tool_definition,
                &tool_natives,
                &|key| if fitted.contains(key) { target } else { 0.0 },
                ChartJoins::Seams,
                None,
                dec,
            )?,
        )
    };
    let operands = [&target, &tool];

    let widest = operands
        .into_iter()
        .flat_map(|operand| {
            operand
                .edges
                .iter()
                .filter(|edge| !edge.chart_only && !edge.uses.is_empty())
                .map(|edge| {
                    edge.ends.into_iter().zip(edge.range).fold(
                        edge.tolerance,
                        |bound, (end, at)| {
                            bound.max(distance(operand.vertices[end], edge.path.point(at)))
                        },
                    )
                })
        })
        .fold(0.0f64, f64::max);
    let mut low = [f64::INFINITY; 3];
    let mut high = [f64::NEG_INFINITY; 3];
    for p in target.vertices.iter().chain(&tool.vertices) {
        for axis in 0..3 {
            low[axis] = low[axis].min(p[axis]);
            high[axis] = high[axis].max(p[axis]);
        }
    }
    let size = distance(low, high);
    if !size.is_finite() || size <= 0.0 {
        return Err(refuse(
            "boolean.tolerant-range",
            "the two bodies have no finite size",
        ));
    }
    let settings = Settings {
        floor,
        // The flattest crossing of a measured edge is not worth looking for
        // across a whole part.
        reach: if proved.is_some() {
            4.0 * (widest + floor) / FLATTEST
        } else {
            (4.0 * (widest + floor) / FLATTEST).min(40.0 * (widest + 1e-5))
        },
        measured: proved.is_none(),
        size,
        target: fit.to_f64_nearest(),
        tolerance: fit,
    };

    let mut found = section::Certified::default();
    if let Some(certified) = certified {
        target.localise(stock.definition, &certified.faces, certified.radius, dec)?;
        let face_of = |key: &str| {
            target
                .faces
                .iter()
                .position(|face| face.key == key)
                .map(|index| target.group_of[index])
                .ok_or_else(|| {
                    refuse(
                        "boolean.tolerant-section",
                        format!("certified face {key} is not in the source"),
                    )
                })
        };
        for face in &certified.faces {
            found.faces.insert(face_of(face)?);
        }
        for (edge, face, point) in &certified.crossings {
            let index = tool
                .edges
                .iter()
                .position(|own| own.key == *edge)
                .ok_or_else(|| {
                    refuse(
                        "boolean.tolerant-section",
                        format!("certified crossing names no tool edge {edge}"),
                    )
                })?;
            found.crossings.push((index, face_of(face)?, *point));
        }
        for (face, tool_face, count) in &certified.arcs {
            let other = tool
                .faces
                .iter()
                .position(|own| own.key == *tool_face)
                .map(|index| tool.group_of[index])
                .ok_or_else(|| {
                    refuse(
                        "boolean.tolerant-section",
                        format!("certified section names no tool face {tool_face}"),
                    )
                })?;
            found.arcs.insert([face_of(face)?, other], *count);
        }
    }
    let operands = [&target, &tool];
    let trace = |what: &str| {
        if std::env::var_os("BORE_DEBUG").is_some() {
            eprintln!(
                "DEBUG stage {what} {}",
                catallax_numbers::current_operation_work().used
            )
        }
    };
    trace("read");
    let contacts = section::contacts(operands, &settings, dec)?;
    let physical = section::crossings(operands, &contacts, &found, &settings, dec)?;
    trace("crossings");
    let mut traces = section::physical_traces(operands, &physical, &found, &settings, dec)?;
    trace("traces");
    section::unseen(operands, &contacts, &found, &mut traces, &settings, dec)?;
    trace("unseen");
    if let Some((round, false)) = round
        && let Some(turn) = (round.seam)(&section::sections(&tool, &physical, &traces))
    {
        return Ok(Combined::Turned(turn));
    }
    let touched = |operand: &Operand, side: Side| -> Option<BTreeSet<usize>> {
        settings.measured.then(|| {
            traces
                .iter()
                .flat_map(|trace| operand.charts(trace.faces[side as usize]).iter().copied())
                .collect()
        })
    };
    let cut_faces = [touched(&target, Side::Target), touched(&tool, Side::Tool)];
    let [target_faces, tool_faces] = cut_faces;
    let target = target.unseamed(target_faces, floor, dec)?;
    let tool = tool.unseamed(tool_faces, floor, dec)?;
    let operands = [&target, &tool];

    let mut vertices = Vertices {
        points: target
            .vertices
            .iter()
            .chain(&tool.vertices)
            .copied()
            .collect(),
        exact: target
            .positions
            .iter()
            .chain(&tool.positions)
            .cloned()
            .collect(),
        keys: target
            .vertex_keys
            .iter()
            .cloned()
            .map(Some)
            .chain(
                tool.vertex_keys
                    .iter()
                    .map(|old| Some(format!("{key}/{old}"))),
            )
            .collect(),
        tool_starts: target.vertices.len(),
        made_start: target.vertices.len() + tool.vertices.len(),
    };

    // Faces of the tool that lie in a face of the target. Where the two
    // bodies are on opposite sides of the plane, a union takes that part of
    // the target's face away, as a boss standing on it does; where they are
    // on the same side, a subtraction does, as a cut that starts flush with
    // it. In the other two cases the target's face stays whole. The tool's
    // face is in the result in none of the four.
    let mut imprints: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    let mut lying = BTreeSet::new();
    let mut resting = BTreeSet::new();
    for contact in &contacts {
        let [face, tool_face] = contact.faces;
        lying.insert(tool_face);
        if contact.same == (kind == BooleanKind::Subtract) {
            imprints.entry(face).or_default().push(tool_face);
        }
        for (edge, _) in tool.faces[tool_face].loops.iter().flatten() {
            resting.insert(Rail::Piece {
                side: Side::Tool,
                edge: *edge,
                piece: 0,
            });
        }
    }
    // Assembly. The rim crossings go onto the chart pieces of their rims,
    // and each traced curve is cut where it passes a chart ruling. Nothing
    // is found from here on.
    let crossings = section::assembly_crossings(operands, physical, &mut vertices, &settings, dec)?;
    let (chords, splits) =
        section::chords(operands, &crossings, traces, &mut vertices, &settings, dec)?;
    let mut cuts = Cuts([
        vec![Vec::new(); target.edges.len()],
        vec![Vec::new(); tool.edges.len()],
    ]);
    {
        let mut add = |side: Side, edge: usize, at: f64, vertex: usize| {
            if !operands[side as usize].edges[edge]
                .ends
                .into_iter()
                .any(|end| vertices.of(side, end) == vertex)
            {
                cuts.0[side as usize][edge].push((at, vertex));
            }
        };
        for crossing in &crossings {
            add(crossing.side, crossing.edge, crossing.at, crossing.vertex);
            if let Some((edge, at)) = crossing.chart {
                add(crossing.side.other(), edge, at, crossing.vertex);
            }
        }
        for split in &splits {
            add(split.side, split.edge, split.at, split.vertex);
        }
    }
    for side in [Side::Target, Side::Tool] {
        for (edge, row) in cuts.0[side as usize].iter_mut().enumerate() {
            let operand_edge = &operands[side as usize].edges[edge];
            let rising = operand_edge.range[1] >= operand_edge.range[0];
            row.sort_by(|a, b| {
                if rising {
                    a.0.total_cmp(&b.0)
                } else {
                    b.0.total_cmp(&a.0)
                }
            });
        }
    }
    if vertices
        .points
        .iter()
        .flatten()
        .any(|value| !value.is_finite())
    {
        return Err(refuse(
            "boolean.tolerant-range",
            "a new vertex has no finite position",
        ));
    }
    let mut found = regions::regions(
        operands,
        &cuts,
        &chords,
        &imprints,
        &lying,
        &mut resting,
        &vertices,
        &settings,
        dec,
    )?;

    // Two regions of one body that share a piece of an old edge are on the
    // same side of the other body, because no piece crosses its boundary.
    // An edge of a tool face that lies in a face of the target is on the
    // target's boundary, and says nothing of the faces either side of it.
    let mut users: BTreeMap<Rail, Vec<usize>> = BTreeMap::new();
    for (index, region) in found.iter().enumerate() {
        if region.coincident {
            continue;
        }
        for dart in region.loops.iter().flatten() {
            if matches!(dart.rail, Rail::Piece { .. }) && !resting.contains(&dart.rail) {
                users.entry(dart.rail).or_default().push(index);
            }
        }
    }
    let mut group: Vec<usize> = (0..found.len()).collect();
    fn root(group: &mut [usize], mut index: usize) -> usize {
        while group[index] != index {
            group[index] = group[group[index]];
            index = group[index];
        }
        index
    }
    for sharing in users.values() {
        dec.charge_work(1)?;
        for other in &sharing[1..] {
            let (a, b) = (root(&mut group, sharing[0]), root(&mut group, *other));
            group[a] = b;
        }
    }
    let mut sides: BTreeMap<usize, bool> = BTreeMap::new();
    let mut members: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for index in 0..found.len() {
        let at = root(&mut group, index);
        members.entry(at).or_default().push(index);
    }
    for index in 0..found.len() {
        if let Some(inside) = found[index].inside {
            let at = root(&mut group, index);
            if sides
                .insert(at, inside)
                .is_some_and(|known| known != inside)
            {
                if std::env::var_os("BORE_DEBUG").is_some() {
                    for (i, region) in found.iter().enumerate() {
                        if root(&mut group, i) == at {
                            eprintln!(
                                "DEBUG group {:?} {} inside {:?} loops {:?}",
                                region.side,
                                operands[region.side as usize].faces[region.face].key,
                                region.inside,
                                region
                                    .loops
                                    .iter()
                                    .map(|l| l
                                        .iter()
                                        .map(|d| match d.rail {
                                            Rail::Piece { side, edge, piece } => format!(
                                                "{}#{piece}",
                                                operands[side as usize].edges[edge].key
                                            ),
                                            Rail::Chord { chord, segment } =>
                                                format!("c{chord}/{segment}"),
                                        })
                                        .collect::<Vec<_>>())
                                    .collect::<Vec<_>>()
                            );
                        }
                    }
                }
                return Err(refuse(
                    "boolean.tolerant-section",
                    "two parts joined by an uncut edge are on different sides of the other body",
                ));
            }
        }
    }
    for index in 0..found.len() {
        if found[index].coincident {
            continue;
        }
        let at = root(&mut group, index);
        let inside = match sides.get(&at) {
            Some(inside) => *inside,
            None => {
                // Nothing of this part reaches the other body's boundary:
                // one of its vertices says where all of it is. A vertex of
                // an edge that lies in the other body's face is on that
                // boundary, and is not asked.
                let side = found[index].side;
                let mut asked = None;
                'search: for member in &members[&at] {
                    for dart in found[*member].loops.iter().flatten() {
                        let Rail::Piece { side, edge, piece } = dart.rail else {
                            continue;
                        };
                        if resting.contains(&dart.rail) {
                            continue;
                        }
                        let ends = cuts.ends(operands, &vertices, side, edge, piece);
                        let on_boundary = |vertex: usize| {
                            resting.iter().any(|rail| {
                                let Rail::Piece { side, edge, piece } = *rail else {
                                    return false;
                                };
                                cuts.ends(operands, &vertices, side, edge, piece)
                                    .contains(&vertex)
                            })
                        };
                        if let Some(vertex) = ends.into_iter().find(|vertex| !on_boundary(*vertex))
                        {
                            asked = Some(vertex);
                            break 'search;
                        }
                    }
                }
                let Some(vertex) = asked else {
                    return Err(refuse(
                        "boolean.tolerant-side",
                        "a part the other body's boundary does not cross has no vertex off that boundary",
                    ));
                };
                let inside = contains(
                    operands[1 - side as usize],
                    vertices.points[vertex],
                    &settings,
                    dec,
                )?;
                sides.insert(at, inside);
                inside
            }
        };
        found[index].inside = Some(inside);
    }

    // What is kept: the target outside the tool, and the tool's boundary
    // inside the target for a subtraction, turned over, or outside it for a
    // union.
    let keep = |region: &Region| -> bool {
        if region.coincident {
            return false;
        }
        let inside = region.inside.expect("every region has a side");
        match (kind, region.side) {
            (BooleanKind::Subtract, Side::Tool) => inside,
            _ => !inside,
        }
    };
    let staged = |stage: &str, mut refusal: Refusal| {
        refusal.detail = format!("Boolean with a tolerant body, {stage}: {}", refusal.detail);
        refusal
    };
    let admit = |definition, native_trims, dec: &mut Decider| {
        Ball::with_series_reciprocals(|| match proved.zip(bounds.as_ref()) {
            Some((source, bounds)) => {
                source.rebuild_with_certified_edges(definition, native_trims, bounds, dec)
            }
            None => (stock.admit)(definition, native_trims, dec),
        })
        .map_err(|refusal| {
            if refusal.code == "numerical.edge-proof" {
                refuse("boolean.tolerant-fit", refusal.detail)
            } else {
                staged("admission", refusal)
            }
        })
    };
    let flipped = |region: &Region| kind == BooleanKind::Subtract && region.side == Side::Tool;
    let kept: Vec<&Region> = found.iter().filter(|region| keep(region)).collect();
    if let Some((round, _)) = round
        && kept
            .iter()
            .any(|region| region.side == Side::Tool && (round.idle)(&tool.faces[region.face].key))
    {
        return Ok(Combined::Busy);
    }
    if kept.iter().all(|region| region.side == Side::Target)
        && found
            .iter()
            .filter(|region| region.side == Side::Target)
            .all(keep)
    {
        // The tool takes nothing away and adds nothing.
        return Ok(Combined::Built(Built {
            body: admit(stock.definition.clone(), stock.native_trims.to_vec(), dec)?,
            origins: stock
                .definition
                .faces
                .iter()
                .map(|face| (face.key.clone(), origins(&face.key)))
                .collect(),
        }));
    }
    if !kept.iter().any(|region| region.side == Side::Target) && kind == BooleanKind::Subtract {
        return Err(refuse(
            "boolean.tolerant-empty",
            "the tool removes the whole body",
        ));
    }

    // One closed shell: every rail used once each way, and every kept
    // region reached from the first across shared rails.
    let mut uses: BTreeMap<Rail, [usize; 2]> = BTreeMap::new();
    let mut joined: Vec<usize> = (0..kept.len()).collect();
    let mut first_user: BTreeMap<Rail, usize> = BTreeMap::new();
    for (index, region) in kept.iter().enumerate() {
        for dart in region.loops.iter().flatten() {
            let way = usize::from(dart.forward != flipped(region));
            uses.entry(dart.rail).or_default()[way] += 1;
            match first_user.get(&dart.rail) {
                Some(other) => {
                    let (a, b) = (root(&mut joined, index), root(&mut joined, *other));
                    joined[a] = b;
                }
                None => {
                    first_user.insert(dart.rail, index);
                }
            }
        }
    }
    if uses.values().any(|count| *count != [1, 1]) {
        return Err(refuse(
            "boolean.tolerant-section",
            "the kept faces do not close: an edge of the result is not used once each way",
        ));
    }
    let shells: BTreeSet<usize> = (0..kept.len())
        .map(|index| root(&mut joined, index))
        .collect();
    if shells.len() != 1 {
        return Err(refuse(
            "boolean.tolerant-shells",
            format!(
                "the result has {} shells, a void or separate pieces, and a body with tolerant entities holds one",
                shells.len()
            ),
        ));
    }

    if settings.measured {
        let (definition, native_trims, origins) = result::assemble(
            stock,
            (&tool_definition, &tool_natives, &tool_origins),
            operands,
            &cuts,
            &chords,
            &vertices,
            &kept
                .iter()
                .map(|region| (*region, flipped(region)))
                .collect::<Vec<_>>(),
            key,
            origins,
            &settings,
            dec,
        )?;
        trace("assembled");
        let body = admit(definition, native_trims, dec);
        trace("admitted");
        return Ok(Combined::Built(Built {
            body: body?,
            origins,
        }));
    }

    // The result as a model beside the source: old points, curves and
    // surfaces as they are, and the new ones.
    let mut model = Model::new();
    let mut vertex_ids = BTreeMap::new();
    let mut vertex_keys: BTreeMap<String, String> = BTreeMap::new();
    let mut edge_ids: BTreeMap<Rail, EdgeId> = BTreeMap::new();
    let mut edge_keys: BTreeMap<String, String> = BTreeMap::new();
    let mut curve_ids = BTreeMap::new();
    let mut known: BTreeMap<EdgeId, [Rational; 2]> = BTreeMap::new();
    let exact = |value: f64| {
        Rational::from_f64_exact(value)
            .ok_or_else(|| refuse("boolean.tolerant-range", "a parameter is not finite"))
    };
    for rail in uses.keys() {
        dec.charge_work(1)?;
        let mut vertex = |model: &mut Model, index: usize| {
            *vertex_ids.entry(index).or_insert_with(|| {
                let [x, y, z] = vertices.position(index).clone();
                let point = model.geom_mut().add_point(PointDef::Explicit(Point3::new(
                    x.into(),
                    y.into(),
                    z.into(),
                )));
                let id = model.add_vertex(Vertex {
                    point,
                    tolerance: None,
                });
                vertex_keys.insert(
                    format!("{id:?}"),
                    vertices.keys[index]
                        .clone()
                        .unwrap_or_else(|| format!("{key}/v{}", index - vertices.made_start)),
                );
                id
            })
        };
        let (id, name) = match *rail {
            Rail::Piece { side, edge, piece } => {
                let operand_edge = &operands[side as usize].edges[edge];
                let curve = *curve_ids
                    .entry((side, edge))
                    .or_insert_with(|| model.geom_mut().add_curve(operand_edge.curve.clone()));
                let ends = cuts.ends(operands, &vertices, side, edge, piece);
                let range = cuts.range(operands, side, edge, piece);
                let pieces = cuts.pieces(side, edge);
                let parameters = [
                    if piece == 0 {
                        operand_edge.parameters[0].clone()
                    } else {
                        exact(range[0])?
                    },
                    if piece + 1 == pieces {
                        operand_edge.parameters[1].clone()
                    } else {
                        exact(range[1])?
                    },
                ];
                let (start, end) = (vertex(&mut model, ends[0]), vertex(&mut model, ends[1]));
                let id = model.add_edge(Edge {
                    curve,
                    sense: if parameters[0] < parameters[1] {
                        Sense::Same
                    } else {
                        Sense::Reversed
                    },
                    start: Some(start),
                    end: Some(end),
                    tolerance: None,
                });
                known.insert(id, parameters);
                (
                    id,
                    match (side, pieces) {
                        (Side::Target, 1) => operand_edge.key.clone(),
                        (Side::Target, _) => format!("{}/{key}/{piece}", operand_edge.key),
                        (Side::Tool, 1) => format!("{key}/{}", operand_edge.key),
                        (Side::Tool, _) => format!("{key}/{}/{piece}", operand_edge.key),
                    },
                )
            }
            Rail::Chord { chord, segment } => {
                let part = &chords[chord].segments[segment];
                let curve = model.geom_mut().add_curve(part.curve.clone());
                let chain = &chords[chord].chain;
                let (start, end) = (
                    vertex(&mut model, chain[segment]),
                    vertex(&mut model, chain[segment + 1]),
                );
                let id = model.add_edge(Edge {
                    curve,
                    sense: Sense::Same,
                    start: Some(start),
                    end: Some(end),
                    tolerance: None,
                });
                if let Some(parameters) = &part.parameters {
                    known.insert(id, parameters.clone());
                }
                (id, format!("{key}/c{chord}/{segment}"))
            }
        };
        edge_ids.insert(*rail, id);
        edge_keys.insert(format!("{id:?}"), name);
    }
    // Look up the original use, not just the edge. The two uses of a
    // periodic seam have different UVs, even when the 3D curve is identical.
    let mut originals = BTreeMap::new();
    for (side, definition, natives) in [
        (Side::Target, stock.definition, stock.native_trims),
        (Side::Tool, &tool_definition, tool_natives.as_slice()),
    ] {
        let native: BTreeMap<_, _> = natives
            .iter()
            .map(|trim| {
                (
                    (trim.face.as_str(), trim.boundary, trim.use_index),
                    &trim.curve,
                )
            })
            .collect();
        for face in &definition.faces {
            for (boundary, row) in face.loops.iter().enumerate() {
                for (slot, trim) in row.iter().enumerate() {
                    let edge = &definition.edges[trim.edge];
                    originals.insert(
                        (side, face.key.as_str(), edge.key.as_str(), trim.sense),
                        (
                            trim,
                            &edge.parameters,
                            native.get(&(face.key.as_str(), boundary, slot)).copied(),
                        ),
                    );
                }
            }
        }
    }
    let mut copies = BTreeMap::new();
    let mut guides = BTreeMap::new();
    let mut surface_ids = BTreeMap::new();
    let mut face_keys: BTreeMap<String, String> = BTreeMap::new();
    let mut face_counts: BTreeMap<(Side, usize), usize> = BTreeMap::new();
    let mut faces = Vec::with_capacity(kept.len());
    for region in &kept {
        dec.charge_work(1)?;
        let operand_face = &operands[region.side as usize].faces[region.face];
        let surface = *surface_ids
            .entry((region.side, region.face))
            .or_insert_with(|| model.geom_mut().add_surface(operand_face.surface.clone()));
        let turned = flipped(region);
        let mut loops = Vec::with_capacity(region.loops.len());
        for cycle in &region.loops {
            let mut coedges: Vec<_> = cycle
                .iter()
                .map(|dart| Coedge {
                    edge: edge_ids[&dart.rail],
                    sense: if dart.forward != turned {
                        Sense::Same
                    } else {
                        Sense::Reversed
                    },
                })
                .collect();
            if turned {
                coedges.reverse();
            }
            let coedges = coedges
                .into_iter()
                .map(|coedge| model.add_coedge(coedge))
                .collect();
            loops.push(model.add_loop(Loop::Coedges(coedges)));
        }
        let (old, found_origins) = match region.side {
            Side::Target => (operand_face.key.clone(), origins(&operand_face.origin)),
            Side::Tool => (
                format!("{key}/{}", operand_face.key),
                tool_origins
                    .get(operand_face.origin.as_str())
                    .map(|found| (*found).clone())
                    .unwrap_or_default(),
            ),
        };
        let id = model.add_named_face(
            Face {
                surface,
                sense: if (operand_face.sense == Sense::Same) != turned {
                    Sense::Same
                } else {
                    Sense::Reversed
                },
                loops,
                tolerance: None,
            },
            found_origins,
        );
        for dart in region.loops.iter().flatten() {
            let edge_id = edge_ids[&dart.rail];
            if let Rail::Piece { side, edge, .. } = dart.rail
                && side == region.side
            {
                let old = &operands[side as usize].edges[edge];
                let sense = if dart.forward {
                    Sense::Same
                } else {
                    Sense::Reversed
                };
                if let Some(&(trim, parameters, native)) = originals.get(&(
                    side,
                    operand_face.origin.as_str(),
                    old.origin.as_str(),
                    sense,
                )) {
                    let mut copy = CarriedUse::from_trim(trim, native);
                    if copy.restrict(
                        parameters,
                        &known[&edge_id],
                        &operand_face.surface,
                        &old.curve,
                        dec,
                    )? {
                        let sense = if turned {
                            crate::extrude::reverse(sense)
                        } else {
                            sense
                        };
                        copies.insert((id, edge_id, sense), copy);
                        continue;
                    }
                }
            }
            // Any other edge on a face with a binary64 reading of its chart
            // gets its u/v curve here, to the embedding's own fit bound: a
            // new shared curve, a seam, or the second seam of a face that
            // was cut in two. A circle's parameters are the embedding's to
            // find, so its u/v curve is too.
            let Some(parameters) = known.get(&edge_id) else {
                continue;
            };
            let read;
            let path = match dart.rail {
                Rail::Piece { side, edge, .. } => &operands[side as usize].edges[edge].path,
                Rail::Chord { chord, segment } => {
                    match Path::read(&chords[chord].segments[segment].curve, dec)? {
                        Some(path) => {
                            read = path;
                            &read
                        }
                        None => continue,
                    }
                }
            };
            if let Some(curve) = operands[region.side as usize].uv_curve(
                region.face,
                path,
                parameters,
                settings.target / 4.0,
                dec,
            )? {
                guides.insert((id, edge_id), curve);
            }
        }
        // The first part of a face keeps the face's key.
        let count = face_counts.entry((region.side, region.face)).or_insert(0);
        face_keys.insert(
            format!("{id:?}"),
            if *count == 0 {
                old
            } else {
                format!("{old}/{key}/{count}")
            },
        );
        *count += 1;
        faces.push(id);
    }
    let shell = model.add_shell(Shell {
        faces: faces.clone(),
    });
    let lump = model.add_lump(Lump {
        shells: vec![shell],
    });
    let body = model.add_body(Body {
        kind: BodyKind::Solid,
        lumps: vec![lump],
        wires: Vec::new(),
        marks: Default::default(),
    });
    // The proposals claim no exact incidence: admission measures every one.
    let faults: Vec<_> = model
        .check(body)
        .into_iter()
        .filter(|fault| fault.code != "topology.missing-incidence")
        .collect();
    if !faults.is_empty() {
        return Err(refuse(
            "boolean.tolerant-section",
            format!("the kept faces are not a closed body: {faults:?}"),
        ));
    }
    let handover = Handover {
        parameters: known,
        uses: copies,
        guides,
    };
    let (mut definition, mut native_trims) = Ball::with_series_reciprocals(|| {
        definition_from_handover(
            &model,
            body,
            stock.definition.name.clone(),
            &settings.tolerance,
            &handover,
            dec,
        )
    })
    .map_err(|refusal| staged("embedding", refusal))?;
    // The source's keys for what was kept, and the step's for what is new.
    let renamed = |names: &BTreeMap<String, String>, old: &str| {
        names
            .get(old)
            .cloned()
            .unwrap_or_else(|| format!("{key}/{old}"))
    };
    for vertex in &mut definition.vertices {
        vertex.key = renamed(&vertex_keys, &vertex.key);
    }
    for edge in &mut definition.edges {
        edge.key = renamed(&edge_keys, &edge.key);
    }
    for face in &mut definition.faces {
        face.key = renamed(&face_keys, &face.key);
    }
    for native in &mut native_trims {
        native.face = renamed(&face_keys, &native.face);
        native.edge = renamed(&edge_keys, &native.edge);
    }
    let admitted = admit(definition, native_trims, dec)?;
    let origins = faces
        .into_iter()
        .map(|face| {
            (
                renamed(&face_keys, &format!("{face:?}")),
                model.face_origins(face).to_vec(),
            )
        })
        .collect();
    Ok(Combined::Built(Built {
        body: admitted,
        origins,
    }))
}

/// The shells of an exact tool as definitions, each embedded on its own.
pub(crate) fn tool_shells(
    model: &Model,
    tool: BodyId,
    tolerance: &Rational,
    dec: &mut Decider,
) -> Result<Vec<ToolShell>, Refusal> {
    let mut shells = Vec::new();
    use catallax_shapes::Curve;
    for edge in model.edges_of_body(tool) {
        dec.charge_work(1)?;
        if !matches!(
            model.geom().curve(model.edge(edge).curve),
            Curve::Line(_) | Curve::Circle(_) | Curve::BSpline(_)
        ) {
            return Err(refuse(
                "boolean.tolerant-tool-fit",
                format!("the exact tool edge {edge:?} would need a fitted replacement"),
            ));
        }
    }
    let lumps = model.body(tool).lumps.clone();
    let mut scratch = model.clone();
    for lump in lumps {
        dec.charge_work(1)?;
        // Each lump is embedded as a body of its own, beside the model.
        let single = scratch.add_body(Body {
            kind: BodyKind::Solid,
            lumps: vec![lump],
            wires: Vec::new(),
            marks: Default::default(),
        });
        let (definition, native_trims) = Ball::with_series_reciprocals(|| {
            crate::numerical_embedding::definition_from_exact_model(
                &scratch,
                single,
                String::new(),
                tolerance,
                dec,
            )
        })
        .map_err(|mut refusal| {
            refusal.detail = format!("Boolean with a tolerant body, the tool: {}", refusal.detail);
            refusal
        })?;
        let origins = scratch
            .faces_of_body(single)
            .into_iter()
            .map(|face| (format!("{face:?}"), scratch.face_origins(face).to_vec()))
            .collect();
        shells.push(ToolShell {
            definition,
            native_trims,
            origins,
        });
    }
    Ok(shells)
}

#[cfg(test)]
mod tests {
    use super::*;
    use catallax_shapes::{Curve, Pose, RPoint3, RVector3};
    use catallax_topology::numerical::{
        NumericalOptions, build_with_native_trims, tolerance::EntityKind,
    };

    #[test]
    fn certified_boolean_clearance_uses_the_proved_edge_gap() {
        let mut dec = Decider::default();
        let mut model = Model::new();
        let ten = Rational::from(10);
        let exact = catallax_topology::block(
            &mut model,
            [ten.clone(), ten.clone(), ten],
            &Pose::identity(),
        )
        .unwrap();
        let fit = Rational::parse("0.0001").unwrap();
        let mut shell = tool_shells(&model, exact, &fit, &mut dec)
            .unwrap()
            .pop()
            .unwrap();
        shell.definition.name = "Clearance fixture".into();
        let edge = shell
            .definition
            .edges
            .iter_mut()
            .find(|edge| {
                edge.vertices.iter().all(|&index| {
                    let [_, y, z] = &shell.definition.vertices[index].position;
                    y.is_zero() && z.is_zero()
                })
            })
            .unwrap();
        let key = edge.key.clone();
        let Curve::Line(line) = &mut edge.curve else {
            panic!("a block edge is a line")
        };
        line.origin.y = &line.origin.y + &catallax_numbers::Real::from(fit.clone());
        let source = build_with_native_trims(
            shell.definition,
            shell.native_trims,
            NumericalOptions::default(),
            &mut dec,
        )
        .unwrap();
        let stored = source.stored_tolerance(EntityKind::Edge, &key).unwrap();
        let padded = &fit * &Rational::from_ratio(11, 10).unwrap();
        assert!((stored.mm() - &padded).abs() < Rational::parse("0.000000000001").unwrap());
        let gap = &source.tolerances().floor_mm + &(&fit * &Rational::from_ratio(21, 10).unwrap());
        let cos = Rational::from_ratio(3, 5).unwrap();
        let sin = Rational::from_ratio(4, 5).unwrap();
        let half = Rational::from_ratio(1, 2).unwrap();
        let corner = RPoint3::new(
            3.into(),
            &(&fit - &(&half * &cos)) - &(&gap * &sin),
            &(&gap * &cos) - &(&half * &sin),
        );
        let tool = catallax_topology::block_in_frame(
            &mut model,
            &corner,
            &[
                RVector3::new(4.into(), 0.into(), 0.into()),
                RVector3::new(0.into(), cos.clone(), sin.clone()),
                RVector3::new(0.into(), -sin, cos),
            ],
        )
        .unwrap();
        let tool = tool_shells(&model, tool, &fit, &mut dec).unwrap();
        let result = boolean(
            &source,
            &tool,
            BooleanKind::Subtract,
            "clear",
            &|_| Vec::new(),
            None,
            &mut dec,
        )
        .unwrap();
        assert_eq!(result.body.counts().faces, source.counts().faces + 4);
    }
}
