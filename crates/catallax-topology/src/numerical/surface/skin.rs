//! Moves a whole skin of tangent spline faces to one side.
//!
//! A wall is a property of a skin and not of its faces one by one. Moved one
//! by one, two faces no longer share their edge, and two parts of the skin
//! that run into each other are not seen. [`move_skin`] moves every face by
//! the same distance along its normal and gives back a skin with the same
//! vertices, edges, loops and faces. Neighbours that are tangent share their
//! moved edge.
//!
//! - One condition covers folds and parts that meet, and it is proved for the
//!   whole skin before anything is built (`reach.rs`). Where it fails the
//!   answer names the place and the largest distance that is proved to work.
//! - Every moved face carries a bound on its error over the whole face
//!   (`fit.rs`). An edge carries its largest gap to a face, read at stations.
//! - A skin may be closed or open, its surfaces rational or not, its faces
//!   trimmed or not, with sides that are one point. Where a face came from is
//!   not asked.
//!
//! The numbers are binary64 with a margin for rounding. Not claimed: folds
//! smaller than the fit or nearer to a pole than a millionth of the distance,
//! which an imported face can have, and a narrow notch in a free border, whose
//! two sides count as one sheet.

mod carrier;
mod fit;
mod model;
mod net;
mod reach;
mod trim;

use super::guarded;
use carrier::{Carrier, Uv, middle};
use catallax_numbers::{Decider, Refusal};
use net::{V, add, mul, norm, sub};
use reach::Reach;
use trim::Trims;

/// A spline surface, with full knot rows and one row of controls for each
/// step of the first parameter.
#[derive(Clone, Debug, PartialEq)]
pub struct SkinSurface {
    /// The degree along each parameter.
    pub degrees: [usize; 2],
    /// The knots along each parameter.
    pub knots: [Vec<f64>; 2],
    /// The controls in millimetres.
    pub controls: Vec<Vec<[f64; 3]>>,
    /// Positive weights, for a rational surface.
    pub weights: Option<Vec<Vec<f64>>>,
}

/// A spline curve.
#[derive(Clone, Debug, PartialEq)]
pub struct SkinCurve {
    /// The degree.
    pub degree: usize,
    /// The full knot row.
    pub knots: Vec<f64>,
    /// The controls in millimetres.
    pub controls: Vec<[f64; 3]>,
    /// Positive weights, for a rational curve.
    pub weights: Option<Vec<f64>>,
}

/// A corner of the skin.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SkinVertex {
    /// The point in millimetres.
    pub point: [f64; 3],
    /// The largest distance of an edge's end from it.
    pub tolerance_mm: f64,
}

/// An edge of one face, on the skin's free border, or of two.
#[derive(Clone, Debug, PartialEq)]
pub struct SkinEdge {
    /// The curve.
    pub curve: SkinCurve,
    /// The part of the curve that is the edge, ascending.
    pub range: [f64; 2],
    /// The vertices at the two ends of the range.
    pub ends: [usize; 2],
    /// The largest distance of the edge from a face it is on.
    pub tolerance_mm: f64,
}

/// One use of an edge by a loop.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct SkinUse {
    /// The edge.
    pub edge: usize,
    /// Whether the loop runs the way of the edge's parameter.
    pub forward: bool,
}

/// A face. A loop has the face on its left, seen with the face's outward
/// normal up. A pole needs no edge.
#[derive(Clone, Debug, PartialEq)]
pub struct SkinFace {
    /// The surface.
    pub surface: SkinSurface,
    /// Whether the outward normal is the surface's own, the first tangent
    /// crossed with the second.
    pub same: bool,
    /// The boundary.
    pub loops: Vec<Vec<SkinUse>>,
}

/// Faces that are tangent where they share an edge.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Skin {
    /// The corners.
    pub vertices: Vec<SkinVertex>,
    /// The edges.
    pub edges: Vec<SkinEdge>,
    /// The faces.
    pub faces: Vec<SkinFace>,
}

/// What a move may be off by.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SkinOptions {
    /// The largest error of a moved face, in millimetres.
    pub fit_mm: f64,
    /// The largest gap two moved faces may leave at their edge. Faces that
    /// meet at a small angle part by the distance times that angle.
    pub join_mm: f64,
}

impl Default for SkinOptions {
    fn default() -> Self {
        Self {
            fit_mm: 1e-5,
            join_mm: 5e-3,
        }
    }
}

/// A moved skin.
#[derive(Clone, Debug)]
pub struct MovedSkin {
    /// The skin, with the vertices, edges and faces in the order they had.
    pub skin: Skin,
    /// The bound on the error of each face, in millimetres.
    pub error_mm: Vec<f64>,
}

/// Why a skin does not move as far as asked.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum WallStop {
    /// It is curved too tightly.
    Curve,
    /// Two parts of it run into each other.
    Meets,
    /// Neither was found, and neither was ruled out.
    Unsure,
}

/// Where a skin stops, and how far it goes.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct WallLimit {
    /// What stops it.
    pub why: WallStop,
    /// The faces there: one twice where it is one face.
    pub faces: [usize; 2],
    /// The points there: one twice where the skin is curved too tightly.
    pub points: [[f64; 3]; 2],
    /// The largest distance that is proved to work, to three digits. The true
    /// one is a little larger. `None` where the work ran out before
    /// one was proved: what stops the skin is still known.
    pub largest_mm: Option<f64>,
}

/// Why a skin was not moved.
#[derive(Clone, Debug)]
pub enum SkinRefusal {
    /// The distance is too large.
    TooFar(WallLimit),
    /// Two faces, or two parts of one, meet at an angle.
    Crease {
        /// The edge, where it is one.
        edge: Option<usize>,
        /// A face there.
        face: usize,
        /// The place.
        point: [f64; 3],
        /// How far the two moved faces would part.
        parts_mm: f64,
    },
    /// The skin is not one, or the work ran out.
    Other(Refusal),
}

impl From<Refusal> for SkinRefusal {
    fn from(refusal: Refusal) -> Self {
        Self::Other(refusal)
    }
}

/// Refusal code where a skin cannot move as far as asked.
pub const SKIN_TOO_FAR: &str = "surface-body.skin-too-far";
/// Refusal code where the faces of a skin meet at an angle.
pub const SKIN_CREASE: &str = "surface-body.skin-crease";
/// Refusal code for a skin whose parts do not fit each other.
pub const SKIN_MALFORMED: &str = "surface-body.skin-malformed";

impl From<SkinRefusal> for Refusal {
    fn from(refusal: SkinRefusal) -> Self {
        match refusal {
            SkinRefusal::TooFar(limit) => {
                let [p, q] = limit.points.map(near);
                let why = match limit.why {
                    WallStop::Curve => format!("the shape is curved too tightly at {p}"),
                    WallStop::Meets => format!("the two sides at {p} and {q} would meet"),
                    WallStop::Unsure => format!("it could not be checked near {p}"),
                };
                let most = limit.largest_mm.map_or(String::new(), |most| {
                    format!("; the largest that works is {most} mm")
                });
                Self::new(SKIN_TOO_FAR, format!("too thick: {why}{most}"))
            }
            SkinRefusal::Crease {
                point, parts_mm, ..
            } => Self::new(
                SKIN_CREASE,
                format!(
                    "the faces at {} meet at an angle; moved, they would part by {parts_mm:.3} mm",
                    near(point)
                ),
            ),
            SkinRefusal::Other(refusal) => refusal,
        }
    }
}

fn malformed(detail: impl Into<String>) -> Refusal {
    Refusal::new(SKIN_MALFORMED, detail)
}

fn near(p: V) -> String {
    format!("({:.2}, {:.2}, {:.2})", p[0], p[1], p[2])
}

/// `x` cut to three digits.
fn cut(x: f64) -> f64 {
    let digits = 2 - x.log10().floor() as i32;
    let scale = 10f64.powi(digits.abs());
    if digits >= 0 {
        (x * scale).floor() / scale
    } else {
        (x / scale).floor() * scale
    }
}

/// Moves a skin by a distance: outwards where it is positive, into the
/// material where it is negative.
///
/// # Errors
///
/// [`SkinRefusal::TooFar`] where the moved skin would fold or run into itself,
/// with the place and the largest distance that works;
/// [`SkinRefusal::Crease`] where it is not tangent.
pub fn move_skin(
    skin: &Skin,
    distance_mm: f64,
    options: SkinOptions,
    dec: &mut Decider,
) -> Result<MovedSkin, SkinRefusal> {
    guarded(|| match moved(skin, distance_mm, options, dec) {
        Err(SkinRefusal::Other(refusal)) => Err(refusal),
        answer => Ok(answer),
    })?
}

fn moved(
    skin: &Skin,
    distance_mm: f64,
    options: SkinOptions,
    dec: &mut Decider,
) -> Result<MovedSkin, SkinRefusal> {
    if !(distance_mm.is_finite() && distance_mm.abs() > 0.0)
        || !(options.fit_mm > 0.0 && options.join_mm > 0.0)
    {
        return Err(
            malformed("a distance and its tolerances must be numbers other than zero").into(),
        );
    }
    if skin
        .edges
        .iter()
        .any(|e| e.ends.iter().any(|v| *v >= skin.vertices.len()))
    {
        return Err(malformed("an edge names a vertex that is not there").into());
    }
    let carriers = skin
        .faces
        .iter()
        .map(|face| Carrier::new(&face.surface))
        .collect::<Result<Vec<_>, _>>()?;
    dec.charge_work(carriers.iter().map(|c| 16 * c.pieces.len() as u64).sum())?;
    let trims = Trims::new(skin, &carriers, dec)?;
    slit(&trims, options.join_mm, dec)?;
    let loose = tangent(skin, &carriers, &trims, distance_mm, options.join_mm, dec)?;
    let d = distance_mm.abs();
    let mut reach = Reach::new(
        skin,
        &carriers,
        &trims,
        distance_mm.signum(),
        options.fit_mm,
        loose,
        dec,
    )?;
    let found = reach.search(d, dec)?;
    if let Some(stop) = found.stop {
        return Err(SkinRefusal::TooFar(WallLimit {
            why: stop.why,
            faces: stop.faces,
            points: stop.points,
            largest_mm: found.distance.map(cut),
        }));
    }
    build(skin, &carriers, &trims, distance_mm, options, dec)
}

/// Refuses a skin with two borders that lie on each other. Its faces meet
/// there without sharing an edge, and nothing says that they go on into each
/// other: any wall would look as if they ran together.
fn slit(trims: &Trims, join: f64, dec: &mut Decider) -> Result<(), Refusal> {
    let free: Vec<usize> = (0..trims.at.len())
        .filter(|e| trims.of_edge[*e].len() == 1)
        .collect();
    for &e in &free {
        let row = &trims.at[e];
        let (first, last) = (row[0], row[row.len() - 1]);
        let mut place = [0.0; 3];
        let mut lies = true;
        for share in [0.25, 0.5, 0.75] {
            place = trims.rails[e].at(first + share * (last - first));
            dec.charge_work(free.len() as u64)?;
            lies &= free
                .iter()
                .any(|other| *other != e && trims.away(*other, place) <= join);
            if !lies {
                break;
            }
        }
        if lies {
            return Err(malformed(format!(
                "two faces meet near {} without a common edge",
                near(place)
            )));
        }
    }
    Ok(())
}

/// Checks that the skin has one tangent plane along every line inside it, and
/// says how far and at what angle its faces miss each other.
fn tangent(
    skin: &Skin,
    carriers: &[Carrier],
    trims: &Trims,
    distance: f64,
    join: f64,
    dec: &mut Decider,
) -> Result<[f64; 2], SkinRefusal> {
    let outward = |f: usize, uv: Uv| {
        let side = if skin.faces[f].same { 1.0 } else { -1.0 };
        carriers[f].normal(uv).map(|n| mul(n, side))
    };
    let mut loose = [0.0f64; 2];
    for (e, paths) in trims.of_edge.iter().enumerate() {
        let &[a, b] = paths.as_slice() else { continue };
        let (a, b) = (&trims.paths[a], &trims.paths[b]);
        dec.charge_work(a.uv.len() as u64)?;
        for (p, q) in a.uv.iter().zip(&b.uv) {
            let (Some(m), Some(n)) = (outward(a.face, *p), outward(b.face, *q)) else {
                continue;
            };
            let (at, other) = (carriers[a.face].at(*p), carriers[b.face].at(*q));
            let parts = norm(sub(add(at, mul(m, distance)), add(other, mul(n, distance))));
            if parts > join {
                return Err(SkinRefusal::Crease {
                    edge: Some(e),
                    face: a.face,
                    point: at,
                    parts_mm: parts,
                });
            }
            loose = [
                loose[0].max(norm(sub(at, other))),
                loose[1].max(fit::turn(m, n)),
            ];
        }
    }
    // Lines inside a face where its surface keeps no derivative, and sides
    // that are one point.
    for (f, carrier) in carriers.iter().enumerate() {
        for (uv, rows) in carrier.doubtful() {
            let spread = rows
                .iter()
                .map(|n| norm(sub(*n, rows[0])) * distance.abs())
                .fold(0.0, f64::max);
            if spread > join && trims.holds(f, skin.faces[f].same, uv) {
                return Err(SkinRefusal::Crease {
                    edge: None,
                    face: f,
                    point: carrier.at(uv),
                    parts_mm: spread,
                });
            }
        }
    }
    Ok(loose)
}

fn build(
    skin: &Skin,
    carriers: &[Carrier],
    trims: &Trims,
    distance: f64,
    options: SkinOptions,
    dec: &mut Decider,
) -> Result<MovedSkin, SkinRefusal> {
    let mut moved = Vec::with_capacity(skin.faces.len());
    for (f, face) in skin.faces.iter().enumerate() {
        let along = if face.same { distance } else { -distance };
        moved.push(fit::face(
            trims,
            f,
            face.same,
            &carriers[f],
            along,
            options.fit_mm,
            dec,
        )?);
    }
    let mut edges = Vec::with_capacity(skin.edges.len());
    let mut ends: Vec<Vec<V>> = vec![Vec::new(); skin.vertices.len()];
    for (e, edge) in skin.edges.iter().enumerate() {
        let made = fit::edge(skin, e, carriers, &moved, trims, options.fit_mm, dec)?;
        if made.gap > options.join_mm + edge.tolerance_mm {
            return Err(SkinRefusal::Crease {
                edge: Some(e),
                face: trims.of_edge[e].first().map_or(0, |p| trims.paths[*p].face),
                point: skin.vertices[edge.ends[0]].point,
                parts_mm: made.gap,
            });
        }
        let controls = &made.curve.controls;
        ends[edge.ends[0]].push(controls[0]);
        ends[edge.ends[1]].push(controls[controls.len() - 1]);
        edges.push(SkinEdge {
            curve: made.curve,
            range: edge.range,
            ends: edge.ends,
            tolerance_mm: 1.1 * made.gap + 1e-9,
        });
    }
    let vertices = skin
        .vertices
        .iter()
        .zip(&ends)
        .map(|(vertex, ends)| {
            if ends.is_empty() {
                return *vertex;
            }
            let point = middle(ends);
            let off = ends
                .iter()
                .map(|p| norm(sub(*p, point)))
                .fold(0.0, f64::max);
            SkinVertex {
                point,
                tolerance_mm: 1.1 * off + 1e-9,
            }
        })
        .collect();
    let error_mm = moved.iter().map(|face| face.error).collect();
    let faces = skin
        .faces
        .iter()
        .zip(moved)
        .map(|(face, moved)| SkinFace {
            surface: moved.surface,
            same: face.same,
            loops: face.loops.clone(),
        })
        .collect();
    Ok(MovedSkin {
        skin: Skin {
            vertices,
            edges,
            faces,
        },
        error_mm,
    })
}
