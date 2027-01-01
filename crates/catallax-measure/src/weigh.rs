//! The weight of any closed solid over its real faces, with a stated error.
//!
//! A solid comes here as a [`Boundary`]: faces with their surfaces, and edges with
//! their curves, all in ordinary binary64 numbers. What made it does not matter.
//! [`weigh_body`] and [`weigh_numerical`] read the bodies of a [`Model`], and
//! another kind of body needs only a [`Carrier`] for its surfaces and a [`Path`]
//! for its curves.
//!
//! **Method.** By the divergence theorem each property is a sum over the faces, and
//! by Green's theorem the share of a face is an integral along its edges, in the
//! parameters of its surface, of the integral from a fixed line of parameters up to
//! the edge. No face is cut into triangles, and no edge needs a curve in the
//! parameters. See [`face`] for the integrals, and Gonzalez-Ochoa, McCammon and
//! Peters, "Computing moments of objects enclosed by piecewise polynomial surfaces",
//! ACM Transactions on Graphics 17, 1998, and Gunderman, Weiss and Evans, "Spectral
//! mesh-free quadrature for planar regions bounded by rational parametric curves",
//! Computer-Aided Design 130, 2021, for the method.
//!
//! **Edges that are off their faces.** Two faces of an opened or fitted solid each
//! end where the edge is nearest to them, which leaves a slit as wide as the edge is
//! off. The strip from each face to the edge is weighed too. So the boundary always
//! closes, and the weight does not depend on where the solid stands.
//!
//! **The stated error** has two parts, added up. The first is what two rules of
//! different order differ by, with the rounding. The second is the tolerance of each
//! face or its edges, whichever is more, over the face's area: the solid means no
//! more than that. An exact solid has no second part. The error is an estimate with
//! room, and no proof. [`crate::volume`] and its siblings prove theirs.

use catallax_numbers::{Decider, Refusal};
use catallax_shapes::binary64::vector::{V, add, length, scaled, sub};
use catallax_shapes::binary64::{Jet, Uv};
use catallax_topology::{BodyId, BodyKind, Model};

mod face;
mod read;
mod rules;
mod skins;
#[cfg(test)]
mod tests;

pub use skins::{NetSkin, RoundSkin};

/// How one parameter of a surface runs.
#[derive(Clone, Debug, Default)]
pub struct Way {
    /// Its ends, or one whole turn. None where it goes on for ever.
    pub limits: Option<[f64; 2]>,
    /// Whether its two ends are one place.
    pub closes: bool,
    /// The values at which the whole line of the other parameter is one point.
    pub points: Vec<f64>,
    /// The values between the ends where the surface may bend otherwise before than
    /// after, or where a stretch gets long for one rule.
    pub breaks: Vec<f64>,
}

/// A surface in binary64.
pub trait Carrier {
    /// How each parameter runs.
    fn ways(&self) -> [Way; 2];
    /// The point with its first and second derivatives, at a place inside the limits.
    fn jet(&self, uv: Uv) -> Jet;
    /// [`Self::jet`] at some places along a line, where the parameter `across` changes
    /// and the other is `at`. A surface that can share work between them does so.
    fn jets(&self, across: usize, at: f64, places: &[f64], each: &mut dyn FnMut(Jet)) {
        for place in places {
            let mut uv = [at; 2];
            uv[across] = *place;
            each(self.jet(uv));
        }
    }
    /// The place of the nearest point. `near` is a place close by, where the search may
    /// start.
    fn foot(&self, p: V, near: Option<Uv>) -> Uv;
    /// The place of the nearest point of the whole surface. `near` makes the search
    /// shorter and does not change what it finds.
    fn nearest(&self, p: V, _near: Uv) -> Uv {
        self.foot(p, None)
    }
}

impl<T: Carrier + ?Sized> Carrier for &T {
    fn ways(&self) -> [Way; 2] {
        (**self).ways()
    }
    fn jet(&self, uv: Uv) -> Jet {
        (**self).jet(uv)
    }
    fn jets(&self, across: usize, at: f64, places: &[f64], each: &mut dyn FnMut(Jet)) {
        (**self).jets(across, at, places, each);
    }
    fn foot(&self, p: V, near: Option<Uv>) -> Uv {
        (**self).foot(p, near)
    }
    fn nearest(&self, p: V, near: Uv) -> Uv {
        (**self).nearest(p, near)
    }
}

/// A curve in binary64.
pub trait Path {
    /// The point and its derivative.
    fn at(&self, t: f64) -> [V; 2];
}

/// A finite edge.
pub struct Edge<'a> {
    /// Its curve.
    pub path: Box<dyn Path + 'a>,
    /// The parameters it runs between, the lower first.
    pub range: [f64; 2],
    /// The parameters between them where the curve may bend otherwise before than
    /// after.
    pub breaks: Vec<f64>,
    /// How far it may be from its faces, in millimetres. Zero for an exact edge.
    pub tolerance: f64,
}

/// An edge in a face's boundary, and whether it is travelled with its parameter.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Use {
    /// The edge's place in the list.
    pub edge: usize,
    /// Whether it is travelled the way its parameter grows.
    pub forward: bool,
}

/// A face. Travelling along a loop with the outward side up, the face is on the left.
pub struct Face<'a> {
    /// Its surface.
    pub surface: Box<dyn Carrier + 'a>,
    /// Whether the outward side is that of the first derivative cross the second.
    pub same: bool,
    /// Whether that may be wrong and the loops are right. A band that a ball leaves where
    /// it rolls along a rim is stored so: nothing ties its sense to its parameters.
    pub loops_tell: bool,
    /// Its boundary. None for a whole closed surface.
    pub loops: Vec<Vec<Use>>,
    /// How far the surface may be from the one it stands for, in millimetres.
    pub tolerance: f64,
}

/// The faces and edges of one solid.
#[derive(Default)]
pub struct Boundary<'a> {
    /// The edges. One that no face uses counts for nothing.
    pub edges: Vec<Edge<'a>>,
    /// The faces, those of hollows too.
    pub faces: Vec<Face<'a>>,
}

/// A number, and how far off it may be.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Measured {
    /// The number.
    pub value: f64,
    /// The stated error, never below zero.
    pub error: f64,
}

/// The share of one face, in the order of the boundary's faces.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct FaceWeight {
    /// Its area.
    pub area: Measured,
    /// The middle of its area.
    pub centroid: [Measured; 3],
}

/// What a solid of density one weighs. Lengths are in millimetres.
#[derive(Clone, Debug, PartialEq)]
pub struct Weight {
    /// The volume.
    pub volume: Measured,
    /// The area of all faces.
    pub area: Measured,
    /// The centre of mass.
    pub centroid: [Measured; 3],
    /// The inertia about the centre of mass along the model's axes. An entry off the
    /// diagonal is the product of inertia with its sign turned, as in
    /// [`crate::InertiaTensor`].
    pub inertia: [[Measured; 3]; 3],
    /// Each face.
    pub faces: Vec<FaceWeight>,
}

impl Weight {
    /// The weight of the same solid moved by so many millimetres along each axis. Only the
    /// centres say where a solid stands.
    pub fn move_by(&mut self, by: [f64; 3]) {
        let faces = self.faces.iter_mut().map(|face| &mut face.centroid);
        for centre in faces.chain([&mut self.centroid]) {
            for (c, by) in centre.iter_mut().zip(by) {
                if by != 0.0 {
                    c.value += by;
                    c.error += f64::EPSILON * by.abs();
                }
            }
        }
    }
}

/// The share of its area that a boundary may leave open at most, whatever its tolerances
/// and the corners its edges miss would explain. Past that it has a hole, and what it holds
/// is anybody's guess.
const OPEN: f64 = 1e-3;

/// The relative accuracy of the quadrature where no other is asked for.
pub const WITHIN: f64 = 1e-9;

pub(super) fn refuse(code: &'static str, detail: impl Into<String>) -> Refusal {
    Refusal::new(code, detail)
}

/// Weighs a solid of a model. `within` is the accuracy of the quadrature against the
/// solid's size.
pub fn weigh_body(
    model: &Model,
    body: BodyId,
    within: f64,
    dec: &mut Decider,
) -> Result<Weight, Refusal> {
    if model.body(body).kind != BodyKind::Solid {
        return Err(refuse(
            "measure.not-solid",
            "only a closed solid has a weight",
        ));
    }
    weigh(&read::model(model, body, dec)?, within, dec)
}

/// Weighs a solid. `within` is the accuracy of the quadrature against the solid's
/// size. A closer one costs more and changes nothing about the tolerances.
pub fn weigh(boundary: &Boundary<'_>, within: f64, dec: &mut Decider) -> Result<Weight, Refusal> {
    let (total, about, reach, faces) = summed(boundary, within, dec)?;
    total.whole(about, reach, faces)
}

/// The volume that closed faces hold, as they look: below zero where they look into the
/// solid. [`weigh`] refuses such a solid. This is for whoever has to tell it from one
/// that is only too thin for its tolerances.
pub fn volume(
    boundary: &Boundary<'_>,
    within: f64,
    dec: &mut Decider,
) -> Result<Measured, Refusal> {
    let (total, ..) = summed(boundary, within, dec)?;
    Ok(Measured {
        value: total.value[face::VOLUME],
        error: total.error[face::VOLUME],
    })
}

/// What the faces of a boundary share, about a point, and how far the boundary gets
/// from there.
fn summed(
    boundary: &Boundary<'_>,
    within: f64,
    dec: &mut Decider,
) -> Result<(face::Share, V, f64, Vec<FaceWeight>), Refusal> {
    closed(boundary)?;
    let (about, reach) = place(boundary)?;
    let within = within.max(1e-13);
    let mut total = face::Share::default();
    let mut faces = Vec::with_capacity(boundary.faces.len());
    let far = length(about) + reach;
    for (index, own) in boundary.faces.iter().enumerate() {
        let share = face::share(own, &boundary.edges, about, reach, within, dec)
            .map_err(|refusal| at_face(index, refusal))?;
        let area = Measured {
            value: share.area(),
            error: share.error[face::AREA],
        };
        let centroid = std::array::from_fn(|i| {
            let k = face::AREA + 1 + i;
            quotient(share.value[k], share.error[k], area, about[i], far)
        });
        faces.push(FaceWeight { area, centroid });
        total.add(&share);
    }
    Ok((total, about, reach, faces))
}

fn at_face(index: usize, refusal: Refusal) -> Refusal {
    // A limit is no fault of the face.
    if refusal.code.starts_with("measure.") {
        Refusal::new(refusal.code, format!("face {index}: {}", refusal.detail))
    } else {
        refusal
    }
}

/// A first moment over what it is the moment of, from another origin.
fn quotient(moment: f64, error: f64, of: Measured, from: f64, far: f64) -> Measured {
    let own = moment / of.value;
    Measured {
        value: from + own,
        error: (error + own.abs() * of.error) / of.value + f64::EPSILON * far,
    }
}

impl face::Share {
    /// The solid's properties from the sum over its faces.
    fn whole(&self, about: V, reach: f64, faces: Vec<FaceWeight>) -> Result<Weight, Refusal> {
        let of = |k: usize| Measured {
            value: self.value[k],
            error: self.error[k],
        };
        // The outward areas of a closed boundary sum to nothing. A face read the wrong
        // way round, or on the wrong side of its edges, leaves something.
        // No sum of areas is known any better than the area itself, which the tolerances of
        // the edges leave open by a strip along each.
        let area = of(face::AREA);
        let open: V = std::array::from_fn(|i| self.value[face::NORMAL + i]);
        let allowed: V = std::array::from_fn(|i| self.error[face::NORMAL + i]);
        let allowed = (length(allowed) + area.error).min(OPEN * area.value);
        if length(open) > allowed + 1e-7 * area.value {
            return Err(refuse(
                "measure.open-boundary",
                format!(
                    "the faces do not close: their outward areas leave {:.3e} of {:.6e} square millimetres",
                    length(open),
                    area.value
                ),
            ));
        }
        // By as much as the boundary is open the volume hangs on where it is summed about.
        let mut volume = of(face::VOLUME);
        volume.error += length(open) * reach / 3.0;
        if volume.value <= volume.error {
            return Err(refuse(
                "measure.no-volume",
                format!(
                    "the solid measures {:.6e} cubic millimetres, give or take {:.1e}",
                    volume.value, volume.error
                ),
            ));
        }
        let far = length(about) + reach;
        let own: [Measured; 3] = std::array::from_fn(|i| {
            let k = face::FIRST + i;
            quotient(self.value[k], self.error[k], volume, 0.0, 0.0)
        });
        // A cube as wide as the box is long from corner to corner holds the solid. An
        // error larger than what that allows says less than the box does.
        for (name, error, most) in [
            ("volume", volume.error, reach.powi(3)),
            ("area", area.error, 6.0 * reach.powi(2)),
            (
                "centre",
                own.iter().map(|x| x.error).fold(0.0, f64::max),
                reach,
            ),
        ] {
            if error.is_nan() || error > most {
                return Err(refuse(
                    "measure.no-volume",
                    format!(
                        "no {name} can be given: its error is {error:.1e}, and the whole box allows no more than {most:.1e}"
                    ),
                ));
            }
        }
        // Second moments about the centre of mass (the parallel axis theorem).
        let mut second = [[Measured::default(); 3]; 3];
        for (k, (i, j)) in crate::saddle::PAIRS.into_iter().enumerate() {
            let raw = of(face::SECOND + k);
            let (a, b) = (own[i], own[j]);
            let entry = Measured {
                value: raw.value - volume.value * a.value * b.value,
                error: raw.error
                    + (a.value * b.value).abs() * volume.error
                    + volume.value * (a.value.abs() * b.error + b.value.abs() * a.error),
            };
            second[i][j] = entry;
            second[j][i] = entry;
        }
        let inertia = std::array::from_fn(|i| {
            std::array::from_fn(|j| {
                if i == j {
                    let (a, b) = ((i + 1) % 3, (i + 2) % 3);
                    Measured {
                        value: second[a][a].value + second[b][b].value,
                        error: second[a][a].error + second[b][b].error,
                    }
                } else {
                    Measured {
                        value: -second[i][j].value,
                        error: second[i][j].error,
                    }
                }
            })
        });
        Ok(Weight {
            volume,
            area,
            centroid: std::array::from_fn(|i| Measured {
                value: about[i] + own[i].value,
                error: own[i].error + f64::EPSILON * far,
            }),
            inertia,
            faces,
        })
    }
}

/// Whether every edge is travelled once each way, or as often one way as the other
/// where more than two faces meet.
fn closed(boundary: &Boundary<'_>) -> Result<(), Refusal> {
    let mut sums = vec![(0_i64, 0_u32); boundary.edges.len()];
    for used in boundary.faces.iter().flat_map(|f| f.loops.iter().flatten()) {
        let (sum, count) = &mut sums[used.edge];
        *sum += if used.forward { 1 } else { -1 };
        *count += 1;
    }
    match sums
        .iter()
        .position(|(sum, count)| *sum != 0 || *count == 1)
    {
        None if !boundary.faces.is_empty() => Ok(()),
        None => Err(refuse("measure.open-boundary", "the solid has no faces")),
        Some(edge) => Err(refuse(
            "measure.open-boundary",
            format!("edge {edge} does not have a face on both sides"),
        )),
    }
}

/// The middle of the solid, and how far its box reaches from corner to corner.
fn place(boundary: &Boundary<'_>) -> Result<(V, f64), Refusal> {
    let mut ends = [[f64::INFINITY; 3], [f64::NEG_INFINITY; 3]];
    let mut take = |p: V| {
        for i in 0..3 {
            ends[0][i] = ends[0][i].min(p[i]);
            ends[1][i] = ends[1][i].max(p[i]);
        }
    };
    for edge in &boundary.edges {
        let [from, to] = edge.range;
        for k in 0..=16 {
            take(edge.path.at(from + (to - from) * f64::from(k) / 16.0)[0]);
        }
    }
    for face in boundary.faces.iter().filter(|face| face.loops.is_empty()) {
        let ways = face.surface.ways();
        let [Some(u), Some(v)] = [ways[0].limits, ways[1].limits] else {
            continue;
        };
        for i in 0..=8 {
            for j in 0..=8 {
                let at = |[from, to]: [f64; 2], k: i32| from + (to - from) * f64::from(k) / 8.0;
                take(face.surface.jet([at(u, i), at(v, j)]).p);
            }
        }
    }
    let reach = length(sub(ends[1], ends[0]));
    if !reach.is_finite() || reach <= 0.0 {
        return Err(refuse("measure.no-volume", "the solid has no size"));
    }
    Ok((scaled(add(ends[0], ends[1]), 0.5), reach))
}
