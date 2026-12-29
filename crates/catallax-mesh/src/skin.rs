//! A body's boundary as points and outward normals in binary64, one form for
//! exact, numerical and tolerant bodies. For readers of shape such as feature
//! recognition: nothing here is proved, and nothing is drawn.

use catallax_import::tolerant::admission::TolerantImport;
use catallax_numbers::{Decider, Refusal};
use catallax_topology::{
    BodyId, BodyKind, FaceId, Model,
    numerical::{NumericalBody, joined_by_edges},
};

use std::{
    collections::{BTreeMap, BTreeSet},
    f64::consts::PI,
};

use crate::PreviewMesh;
use crate::float::{
    DisplayDescription, DisplayOptions, DisplaySurface, describe_readable,
    describe_readable_numerical,
    evaluate::{Projector, add, cross, dot, norm, scale, sub, unit},
};
pub use crate::preview::TolerantSkin;

type Xyz = [f64; 3];

/// How far a wall may be from a true cylinder or cone, as a share of its
/// radius: a spline that stands for one is written to about this.
const ROUND: f64 = 1e-3;
/// How far a wall's normals may lean from the one angle a cone has.
const SLANT: f64 = 1e-3;

/// The boundary of one body.
#[derive(Clone, Debug)]
pub struct Skin<F = FaceId> {
    /// World-space origin in millimetres. Every position is relative to it.
    pub origin: Xyz,
    /// Points along each edge. An edge that could not be read has none.
    pub edges: Vec<Vec<Xyz>>,
    /// The faces that could be read.
    pub faces: Vec<SkinFace<F>>,
    /// The faces that could not.
    pub unread: Vec<F>,
    /// For each shell, whether it bounds a hollow inside the material. Such a
    /// shell has no way in from outside.
    pub hollows: Vec<bool>,
}

/// One face.
#[derive(Clone, Debug)]
pub struct SkinFace<F = FaceId> {
    /// Its name in the body.
    pub face: F,
    /// The cylinder or cone it lies on, whatever form the body keeps it in.
    pub wall: Option<Wall>,
    /// Index into [`Skin::hollows`].
    pub shell: usize,
    /// Whether its normals were looked for. On a tolerant body they can be
    /// dear, and a face far from any wall goes without:
    /// [`TolerantSkin::seek`] finds them.
    pub sought: bool,
    /// Every use of an edge in its boundaries. A seam is there twice.
    pub uses: Vec<SkinUse>,
}

/// One use of an edge by a face.
#[derive(Clone, Debug)]
pub struct SkinUse {
    /// Index into [`Skin::edges`].
    pub edge: usize,
    /// Whether the boundary runs along the edge. With the normal up, the face
    /// is to its left.
    pub forward: bool,
    /// The unit normal out of the material at each of the edge's points, in
    /// the order of those points. Zero where the surface has none or it was not
    /// looked for.
    pub normals: Vec<Xyz>,
}

/// A circular cylinder or cone.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Wall {
    /// A point of the axis.
    pub point: Xyz,
    /// Unit direction of the axis.
    pub axis: Xyz,
    /// The radius at the point. On a cone it can be zero or less.
    pub radius: f64,
    /// Radius gained for each millimetre along the axis; zero on a cylinder.
    pub slope: f64,
}

impl Wall {
    /// How far along the axis a position is, and the vector to it from there.
    pub fn split(&self, position: Xyz) -> (f64, Xyz) {
        let from = sub(position, self.point);
        let along = dot(from, self.axis);
        (along, sub(from, scale(self.axis, along)))
    }

    /// The radius at a distance along the axis.
    pub fn radius_at(&self, along: f64) -> f64 {
        self.radius + self.slope * along
    }

    /// The cylinder or cone through points with the given unit normals, or
    /// `None` when they lie on neither.
    ///
    /// The normals of such a wall all make one angle with its axis, so their
    /// ends lie on a circle about it. The widest triangle in that circle gives
    /// the axis. Each point less its radius along its normal is then a point
    /// of the axis, which gives the radius and the place.
    pub fn through(samples: &[(Xyz, Xyz)]) -> Option<Self> {
        let first = samples.first()?.1;
        let widest = |size: &dyn Fn(Xyz) -> f64| {
            samples
                .iter()
                .max_by(|a, b| size(a.1).total_cmp(&size(b.1)))
                .copied()
        };
        let second = widest(&|n| norm(sub(n, first)))?;
        let across = sub(second.1, first);
        let third = widest(&|n| norm(cross(across, sub(n, first))))?;
        let square = cross(across, sub(third.1, first));
        if norm(across) < 0.05 || norm(square) < 1e-5 {
            return None;
        }
        let axis = unit(square)?;
        let lean = dot(first, axis);
        let flat = libm::sqrt(1.0 - lean * lean);
        if flat < 0.05
            || samples
                .iter()
                .any(|(_, n)| (dot(*n, axis) - lean).abs() > SLANT)
        {
            return None;
        }
        // With s the side the material is on and m the unit normal across the
        // axis, a point is C + s r(z) m, and s r(z) = R - (lean / flat) z.
        let gain = -lean / flat;
        let read = |(p, n): (Xyz, Xyz)| {
            let along = dot(p, axis);
            let level = sub(p, scale(axis, along));
            let m = scale(sub(n, scale(axis, dot(n, axis))), 1.0 / flat);
            (along, m, sub(level, scale(m, gain * along)))
        };
        let (_, m0, q0) = read(samples[0]);
        let (_, m1, q1) = read(second);
        let apart = sub(m1, m0);
        let signed = dot(sub(q1, q0), apart) / dot(apart, apart);
        let count = samples.len() as f64;
        let mut point = [0.0; 3];
        for &sample in samples {
            let (_, m, q) = read(sample);
            point = add(point, scale(sub(q, scale(m, signed)), 1.0 / count));
        }
        let (mut most, mut sum) = (0.0_f64, 0.0);
        for &sample in samples {
            let local = signed + gain * read(sample).0;
            most = most.max(local.abs());
            sum += local;
        }
        let fits = samples.iter().all(|&sample| {
            let (_, m, q) = read(sample);
            norm(sub(sub(q, scale(m, signed)), point)) <= ROUND * most
        });
        if !fits || !most.is_finite() || most <= 0.0 {
            return None;
        }
        let side = if sum < 0.0 { -1.0 } else { 1.0 };
        Some(if gain.abs() < SLANT {
            Self {
                point,
                axis,
                radius: side * sum / count,
                slope: 0.0,
            }
        } else {
            Self {
                point,
                axis,
                radius: side * signed,
                slope: side * gain,
            }
        })
    }
}

/// How finely edges are read. Their points are the curves' own at any spacing,
/// and a body of any size is read whole.
fn reading() -> DisplayOptions {
    DisplayOptions {
        chord_tolerance: 0.05,
        max_edge_points: usize::MAX,
    }
}

/// The boundary of a body in a model, exact or with recorded tolerances. A
/// face that cannot be read is named and the others stay.
pub fn skin_body(model: &Model, body: BodyId) -> Result<Skin, Refusal> {
    let mut unread = Vec::new();
    let description = describe_readable(model, body, &reading(), &mut unread)?;
    let mut skin = from_description(description);
    skin.unread.extend(unread.into_iter().map(|(face, _)| face));
    // A piece's outer shell comes first, then its hollows.
    let lumps = model.body(body).lumps.iter().map(|lump| {
        let shells = model.lump(*lump).shells.iter();
        shells
            .map(|shell| model.shell(*shell).faces.clone())
            .collect()
    });
    skin.set_shells(model.body(body).kind == BodyKind::Solid, lumps);
    Ok(skin)
}

/// The boundary of a numerical body, by its own face keys. A face that cannot
/// be read is named and the others stay.
pub fn skin_numerical_body(body: &NumericalBody) -> Result<Skin<String>, Refusal> {
    let mut unread = Vec::new();
    let description = describe_readable_numerical(body, &reading(), &[], &mut unread)?;
    let mut skin = from_description(description);
    skin.unread.extend(unread.into_iter().map(|(face, _)| face));
    let faces = &body.definition().faces;
    let name = |shell: Vec<usize>| -> Vec<String> {
        shell.into_iter().map(|at| faces[at].key.clone()).collect()
    };
    let pieces = body.pieces().into_iter();
    skin.set_shells(
        body.kind() == BodyKind::Solid,
        pieces.map(|piece| piece.into_iter().map(name).collect()),
    );
    Ok(skin)
}

/// The boundary of a tolerant body of an opened STEP file, by the names its
/// faces have there.
///
/// Its shells are those its edges join, and each is an outer one or a hollow by
/// where it lies. A file can list separate solids as the hollows of one, which
/// says that their faces look inwards. Such a shell is turned the right way.
pub fn skin_tolerant_body<'a>(
    import: &'a TolerantImport,
    index: usize,
    dec: &mut Decider,
) -> Result<TolerantSkin<'a>, Refusal> {
    TolerantSkin::read(import, index, dec)
}

impl<F: Ord> Skin<F> {
    /// Takes the shells of each piece of material as the body states them.
    /// The shells of a sheet enclose nothing.
    fn set_shells(&mut self, solid: bool, pieces: impl Iterator<Item = Vec<Vec<F>>>) {
        let mut shell_of = BTreeMap::new();
        self.hollows.clear();
        for (place, shell) in pieces.flat_map(|piece| piece.into_iter().enumerate()) {
            shell_of.extend(shell.into_iter().map(|face| (face, self.hollows.len())));
            self.hollows.push(solid && place > 0);
        }
        for face in &mut self.faces {
            face.shell = shell_of.get(&face.face).copied().unwrap_or(0);
        }
    }

    /// Finds the shells the edges join, and by where each lies whether it is a
    /// hollow. Returns the shells whose faces the body has looking the wrong
    /// way, now turned. `mesh` draws the body and is asked only where there is
    /// more than one shell.
    pub(crate) fn place_shells<E>(
        &mut self,
        mesh: impl FnOnce() -> Result<Option<PreviewMesh<F, E>>, Refusal>,
    ) -> Result<Vec<bool>, Refusal> {
        let shells = joined_by_edges(self.faces.len(), |face| {
            self.faces[face].uses.iter().map(|usage| usage.edge)
        });
        self.hollows = vec![false; shells.len()];
        let mut turned = vec![false; shells.len()];
        for (shell, faces) in shells.iter().enumerate() {
            for face in faces {
                self.faces[*face].shell = shell;
            }
        }
        if shells.len() < 2 {
            return Ok(turned);
        }
        let Some(mesh) = mesh()? else {
            return Ok(turned);
        };
        let shell_of: BTreeMap<&F, usize> = self
            .faces
            .iter()
            .map(|face| (&face.face, face.shell))
            .collect();
        let mut drawn: Vec<Vec<[Xyz; 3]>> = vec![Vec::new(); shells.len()];
        for triangle in &mesh.triangles {
            if let Some(shell) = shell_of.get(&triangle.face) {
                drawn[*shell].push(triangle.vertices.map(|at| mesh.positions[at]));
            }
        }
        let solids: Vec<Drawn> = drawn.into_iter().map(Drawn::new).collect();
        // A shell with a face missing bounds nothing that can be told.
        let shown: BTreeSet<&F> = (mesh.faces.iter())
            .filter(|face| !face.triangles.is_empty())
            .map(|face| &face.face)
            .collect();
        let mut whole = vec![true; shells.len()];
        for (shell, faces) in shells.iter().enumerate() {
            let mut ends = BTreeMap::new();
            for usage in faces.iter().flat_map(|face| &self.faces[*face].uses) {
                *ends.entry(usage.edge).or_insert(0) += 1;
            }
            whole[shell] = ends.values().all(|uses| *uses == 2)
                && faces
                    .iter()
                    .all(|face| shown.contains(&self.faces[*face].face));
        }
        for shell in 0..shells.len() {
            if !whole[shell] {
                continue;
            }
            let round = (0..shells.len())
                .filter(|other| *other != shell && whole[*other])
                .filter(|other| solids[*other].holds(&solids[shell]))
                .count();
            self.hollows[shell] = round % 2 == 1;
            turned[shell] = (solids[shell].volume < 0.0) != self.hollows[shell];
        }
        for face in &mut self.faces {
            if turned[face.shell] {
                for normal in face.uses.iter_mut().flat_map(|usage| &mut usage.normals) {
                    *normal = scale(*normal, -1.0);
                }
            }
        }
        Ok(turned)
    }
}

/// The triangles of one shell.
struct Drawn {
    triangles: Vec<[Xyz; 3]>,
    bounds: [Xyz; 2],
    /// What it encloses, less than zero where its faces look inwards.
    volume: f64,
}

impl Drawn {
    fn new(triangles: Vec<[Xyz; 3]>) -> Self {
        let mut bounds = [[f64::INFINITY; 3], [f64::NEG_INFINITY; 3]];
        for point in triangles.iter().flatten() {
            for i in 0..3 {
                bounds[0][i] = bounds[0][i].min(point[i]);
                bounds[1][i] = bounds[1][i].max(point[i]);
            }
        }
        let from = triangles.first().map_or([0.0; 3], |triangle| triangle[0]);
        let volume = triangles
            .iter()
            .map(|triangle| {
                let [a, b, c] = triangle.map(|point| sub(point, from));
                dot(a, cross(b, c)) / 6.0
            })
            .sum();
        Self {
            triangles,
            bounds,
            volume,
        }
    }

    /// Whether another shell lies inside this one: the greater part of a few
    /// of its places does, since shells may touch.
    fn holds(&self, other: &Self) -> bool {
        let count = other.triangles.len();
        let places = (0..9).map(|i| {
            let [a, b, c] = other.triangles[(2 * i + 1) * count / 18];
            scale(add(a, add(b, c)), 1.0 / 3.0)
        });
        count > 0 && places.filter(|place| self.winds_round(*place)).count() > 4
    }

    /// The solid angle of the triangles from a point, as Van Oosterom and
    /// Strackee (1983) have it: a whole turn inside, none outside.
    fn winds_round(&self, place: Xyz) -> bool {
        let [low, high] = self.bounds;
        if (0..3).any(|i| place[i] < low[i] || place[i] > high[i]) {
            return false;
        }
        let half: f64 = self
            .triangles
            .iter()
            .map(|triangle| {
                let [a, b, c] = triangle.map(|point| sub(point, place));
                let [la, lb, lc] = [a, b, c].map(norm);
                let across = la * lb * lc + dot(a, b) * lc + dot(b, c) * la + dot(c, a) * lb;
                libm::atan2(dot(a, cross(b, c)), across)
            })
            .sum();
        half.abs() > PI
    }
}

fn from_description<F, E>(description: DisplayDescription<F, E>) -> Skin<F> {
    let edges: Vec<Vec<Xyz>> = description.edges.into_iter().map(|e| e.points).collect();
    let mut skin = Skin {
        origin: description.origin,
        edges,
        faces: Vec::with_capacity(description.faces.len()),
        unread: Vec::new(),
        hollows: vec![false],
    };
    for face in description.faces {
        let Some(mut chart) = Projector::new(&face.surface, None) else {
            skin.unread.push(face.face);
            continue;
        };
        let turn = if face.reversed { -1.0 } else { 1.0 };
        let mut at = |uv: [f64; 2]| {
            let uv = chart.canonical(uv);
            let (position, [du, dv]) = chart.jet(uv);
            let normal = unit(cross(du, dv)).map_or([0.0; 3], |n| scale(n, turn));
            (position, normal)
        };
        let mut uses = Vec::new();
        let mut reach = Reach::default();
        let mut beside = Vec::new();
        for usage in face.loops.iter().flat_map(|boundary| &boundary.uses) {
            let mut normals = vec![[0.0; 3]; skin.edges[usage.edge].len()];
            for sample in &usage.samples {
                let (place, normal) = at(sample.uv);
                normals[sample.point] = normal;
                beside.push((place, normal));
                reach.take(sample.uv);
            }
            uses.push(SkinUse {
                edge: usage.edge,
                forward: usage.samples.first().is_none_or(|sample| sample.point == 0),
                normals,
            });
        }
        let wall = match &face.surface {
            DisplaySurface::Cylinder { frame, radius } => Some(Wall {
                point: frame.origin,
                axis: frame.z,
                radius: *radius,
                slope: 0.0,
            }),
            DisplaySurface::Cone { frame, slope } => Some(Wall {
                point: frame.origin,
                axis: frame.z,
                radius: 0.0,
                slope: *slope,
            }),
            DisplaySurface::BSpline(_) | DisplaySurface::EllipticCylinder { .. } => {
                beside.extend(reach.inner().map(&mut at));
                fitted(beside)
            }
            _ => None,
        };
        skin.faces.push(SkinFace {
            face: face.face,
            wall,
            shell: 0,
            sought: true,
            uses,
        });
    }
    skin
}

/// The part of a chart a face's boundary spans.
pub(crate) struct Reach([[f64; 2]; 2]);

impl Default for Reach {
    fn default() -> Self {
        Self([[f64::INFINITY, f64::NEG_INFINITY]; 2])
    }
}

impl Reach {
    pub(crate) fn take(&mut self, uv: [f64; 2]) {
        for (range, value) in self.0.iter_mut().zip(uv) {
            *range = [range[0].min(value), range[1].max(value)];
        }
    }

    /// The same, with the whole of an axis the boundary only names one place
    /// on, as a rim recorded by its two ends does.
    pub(crate) fn or(mut self, whole: [Option<[f64; 2]>; 2]) -> Self {
        for (range, whole) in self.0.iter_mut().zip(whole) {
            if let Some([low, high]) = whole
                && range[1] - range[0] <= 1e-6 * (high - low)
            {
                *range = [low, high];
            }
        }
        self
    }

    /// A few places spread over it, none on its border.
    pub(crate) fn inner(self) -> impl Iterator<Item = [f64; 2]> {
        let place =
            |[low, high]: [f64; 2], step: u32| low + (high - low) * (f64::from(step) + 0.5) / 4.0;
        (0..16_u32).map(move |i| [place(self.0[0], i % 4), place(self.0[1], i / 4)])
    }
}

/// The wall through places of a face, beside its edges and a few between, with
/// the normals there. They are the surface's own: an edge can lie off it by the
/// body's tolerance, which on a small hole is more than a wall may be.
pub(crate) fn fitted(mut places: Vec<(Xyz, Xyz)>) -> Option<Wall> {
    places.retain(|(_, normal)| dot(*normal, *normal) > 0.5);
    Wall::through(&places)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Points of a wall about a tilted axis off the origin, over part of a turn.
    fn wall(slope: f64, inward: bool, turn: f64) -> Vec<(Xyz, Xyz)> {
        let axis = unit([1.0, 2.0, 2.0]).unwrap();
        let x = unit(cross(axis, [0.0, 0.0, 1.0])).unwrap();
        let y = cross(axis, x);
        let mut samples = Vec::new();
        for i in 0..12 {
            for z in [0.0, 3.0] {
                let (s, c) = libm::sincos(turn * f64::from(i) / 11.0);
                let round = add(scale(x, c), scale(y, s));
                let point = add(scale(round, 4.0 + slope * z), scale(axis, z));
                let out = unit(sub(round, scale(axis, slope))).unwrap();
                samples.push((
                    add(point, [20.0, -7.0, 5.0]),
                    if inward { scale(out, -1.0) } else { out },
                ));
            }
        }
        samples
    }

    #[test]
    fn a_wall_is_read_from_its_points_and_normals() {
        for slope in [0.0, 0.2, -1.0] {
            for inward in [false, true] {
                for turn in [1.0, 6.2] {
                    let found = Wall::through(&wall(slope, inward, turn)).unwrap();
                    let (along, off) = found.split([20.0, -7.0, 5.0]);
                    assert!(norm(off) < 1e-6, "{slope} {inward} {turn}: {found:?}");
                    assert!((found.radius_at(along) - 4.0).abs() < 1e-6, "{found:?}");
                    let gain = found.slope * dot(found.axis, unit([1.0, 2.0, 2.0]).unwrap());
                    assert!((gain - slope).abs() < 1e-6, "{found:?}");
                }
            }
        }
    }

    #[test]
    fn a_plane_a_ball_and_a_barrel_are_no_wall() {
        let flat: Vec<_> = (0..9)
            .map(|i| ([f64::from(i % 3), f64::from(i / 3), 0.0], [0.0, 0.0, 1.0]))
            .collect();
        assert_eq!(Wall::through(&flat), None);
        let ball: Vec<_> = (0..40)
            .map(|i| {
                let (s, c) = libm::sincos(f64::from(i));
                let z = f64::from(i % 5) * 0.2 - 0.4;
                let r = libm::sqrt(1.0 - z * z);
                ([r * c, r * s, z], [r * c, r * s, z])
            })
            .collect();
        assert_eq!(Wall::through(&ball), None);
        let mut barrel = wall(0.0, false, 6.2);
        let middle = barrel[4];
        barrel.push((add(middle.0, scale(middle.1, 0.1)), middle.1));
        assert_eq!(Wall::through(&barrel), None);
    }
}
