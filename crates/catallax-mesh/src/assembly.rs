//! One face's mesh as its own result, and the ordered body assembly.
//!
//! Edge sampling fixes every shared boundary vertex before any face is built.
//! A face builder then writes into a [`FaceDraft`]. The draft reads the shared
//! samples and appends only the face's own vertices, triangles and control
//! reports. It finishes as a [`FaceResult`]. Fresh and reused faces both reach
//! the body mesh through [`Assembly::push`], which checks the result's vertex
//! references and the chords it relied on before placing it in face order.

use std::{
    collections::{BTreeMap, BTreeSet},
    ops::Index,
};

use catallax_numbers::{Ball, MarkLog, Refusal};
use catallax_topology::{EdgeId, FaceId, VertexId};

use crate::{
    EdgeMesh, FaceLevel, FaceMesh, Mesh, Triangle, UnavailableControl,
    edges::{Boundaries, Position, Rails},
    failure,
    trims::Wishes,
};

/// Pairs of shared boundary vertices, smaller index first.
pub(crate) type Chords = BTreeSet<(usize, usize)>;

/// The positions one face builder sees: the shared boundary samples, then the
/// face's own vertices numbered from `base`. Indices in between belong to
/// other faces and are never readable here.
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct Positions<'a> {
    shared: &'a [[f64; 3]],
    base: usize,
    local: Vec<[f64; 3]>,
    peak: usize,
}

impl<'a> Positions<'a> {
    fn new(shared: &'a [[f64; 3]], base: usize) -> Self {
        debug_assert!(base >= shared.len());
        Self {
            shared,
            base,
            local: Vec::new(),
            peak: 0,
        }
    }

    /// Positions with no shared prefix, numbered from zero.
    pub(crate) fn detached(local: Vec<[f64; 3]>) -> Positions<'static> {
        Positions {
            shared: &[],
            base: 0,
            peak: 0,
            local,
        }
    }

    /// The face's own vertices, in generation order.
    pub(crate) fn into_local(self) -> Vec<[f64; 3]> {
        self.local
    }

    /// One past the largest readable index.
    pub(crate) fn len(&self) -> usize {
        self.base + self.local.len()
    }

    pub(crate) fn push(&mut self, position: [f64; 3]) {
        self.local.push(position);
    }

    /// Grows a face-local point lattice without discarding its previous samples.
    pub(crate) fn grow_tail(&mut self, start: usize, count: usize) -> &mut [[f64; 3]] {
        let start = start - self.base;
        self.local.resize(start + count, [0.0; 3]);
        &mut self.local[start..]
    }

    /// Drops the face's own vertices from index `len` on.
    pub(crate) fn truncate(&mut self, len: usize) {
        self.peak = self.peak.max(self.local.len());
        self.local.truncate(len.saturating_sub(self.base));
    }
}

impl Index<usize> for Positions<'_> {
    type Output = [f64; 3];

    fn index(&self, index: usize) -> &[f64; 3] {
        if index < self.shared.len() {
            return &self.shared[index];
        }
        let local = index
            .checked_sub(self.base)
            .expect("a face reads only shared samples and its own vertices");
        &self.local[local]
    }
}

/// What one face builder appends, with the shared samples it reads.
#[derive(Debug, PartialEq)]
pub(crate) struct DraftMesh<'a> {
    pub(crate) positions: Positions<'a>,
    /// Shared B-rep boundary polylines, read only.
    pub(crate) edges: &'a [EdgeMesh],
    pub(crate) triangles: Vec<Triangle>,
    pub(crate) faces: Vec<FaceMesh>,
    pub(crate) unavailable_controls: Vec<UnavailableControl>,
}

/// A face builder's workspace. Everything shared is read only, except a cache
/// of exact boundary-vertex enclosures that planar faces fill on demand.
pub(crate) struct FaceDraft<'a> {
    pub(crate) mesh: DraftMesh<'a>,
    pub(crate) edges: &'a BTreeMap<EdgeId, usize>,
    pub(crate) vertices: &'a BTreeMap<VertexId, usize>,
    pub(crate) exact_positions: &'a BTreeMap<usize, Position>,
    pub(crate) enclosures: &'a mut BTreeMap<usize, [Ball; 3]>,
    pub(crate) rails: &'a Rails,
    pub(crate) lower: [Option<FaceVariant>; 2],
    /// Shared chords this face needs split before it can be built.
    pub(crate) wishes: Wishes<'a>,
}

impl<'a> FaceDraft<'a> {
    /// A draft whose own vertices are numbered from `base`.
    pub(crate) fn new(
        shared: &'a Boundaries,
        base: usize,
        enclosures: &'a mut BTreeMap<usize, [Ball; 3]>,
    ) -> Self {
        Self {
            mesh: DraftMesh {
                positions: Positions::new(&shared.mesh.positions, base),
                edges: &shared.mesh.edges,
                triangles: Vec::new(),
                faces: Vec::new(),
                unavailable_controls: Vec::new(),
            },
            edges: &shared.edges,
            vertices: &shared.vertices,
            exact_positions: &shared.exact_positions,
            enclosures,
            rails: &shared.rails,
            lower: [None, None],
            wishes: Wishes::new(&shared.owners),
        }
    }

    /// The finished face, recording the earlier chords it was built against.
    pub(crate) fn finish(
        self,
        face: FaceId,
        shared: BTreeSet<usize>,
        prior: &Chords,
    ) -> Result<FaceResult, Refusal> {
        let DraftMesh {
            positions,
            triangles,
            faces,
            unavailable_controls,
            ..
        } = self.mesh;
        let Ok([report]) = <[FaceMesh; 1]>::try_from(faces) else {
            return Err(failure("a face builder must report its face exactly once"));
        };
        let relies_on = chords_among(prior, &shared);
        Ok(FaceResult {
            face,
            base: positions.base,
            peak: positions.peak.max(positions.local.len()),
            uncompacted: positions.local.len(),
            positions: positions.local,
            triangles,
            lower: self.lower,
            report,
            unavailable_controls,
            shared,
            relies_on,
        })
    }
}

/// One face's complete mesh, independent of the faces built before it.
///
/// Triangle indices below the boundary sample count refer to shared edge
/// samples. Indices from `base` refer to `positions`. The report's triangle
/// range is relative to `triangles` until assembly.
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct FaceResult {
    pub(crate) face: FaceId,
    pub(crate) base: usize,
    /// Maximum local storage before any discarded trial positions.
    pub(crate) peak: usize,
    pub(crate) positions: Vec<[f64; 3]>,
    /// Local storage still occupied when the face was placed.
    pub(crate) uncompacted: usize,
    pub(crate) triangles: Vec<Triangle>,
    pub(crate) lower: [Option<FaceVariant>; 2],
    /// Chord, aspect and angular evidence for the face.
    pub(crate) report: FaceMesh,
    pub(crate) unavailable_controls: Vec<UnavailableControl>,
    /// Samples of the shared edges that bound the face.
    pub(crate) shared: BTreeSet<usize>,
    /// Chords between `shared` samples that earlier faces had emitted when
    /// this face was built. The face's triangulation avoided each of them.
    pub(crate) relies_on: Chords,
}

/// A complete earlier triangulation of the same face sample schedule.
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct FaceVariant {
    pub(crate) triangles: Vec<Triangle>,
    pub(crate) chord: catallax_numbers::Rational,
    pub(crate) local_slots: Vec<usize>,
}

impl FaceResult {
    fn variant(&self, level: FaceLevel) -> Option<&FaceVariant> {
        match level {
            FaceLevel::Preview => self.lower[0].as_ref().or(self.lower[1].as_ref()),
            FaceLevel::Bounded => self.lower[1].as_ref(),
            FaceLevel::Proven => None,
        }
    }

    fn keep_nested_variants(&mut self, boundary: usize) {
        if self.lower.iter().all(Option::is_none) {
            return;
        }
        let signature = |triangles: &[Triangle]| {
            let mut edges = BTreeMap::<_, u8>::new();
            for triangle in triangles {
                for i in 0..3 {
                    let (a, b) = (triangle.vertices[i], triangle.vertices[(i + 1) % 3]);
                    let bit = if a < b { 1 } else { 2 };
                    let directions = edges.entry((a.min(b), a.max(b))).or_default();
                    if a == b || *directions & bit != 0 {
                        return None;
                    }
                    *directions |= bit;
                }
            }
            let mut rim = Chords::new();
            let mut chords = Chords::new();
            for ((a, b), directions) in edges {
                match directions {
                    1 => {
                        rim.insert((a, b));
                    }
                    2 => {
                        rim.insert((b, a));
                    }
                    _ if b < boundary => {
                        chords.insert((a, b));
                    }
                    _ => {}
                }
            }
            Some((rim, chords))
        };
        let Some((rim, chords)) = signature(&self.triangles) else {
            self.lower = [None, None];
            return;
        };
        let points = |triangles: &[Triangle]| {
            triangles
                .iter()
                .flat_map(|triangle| triangle.vertices)
                .collect::<BTreeSet<_>>()
        };
        let mut available = points(&self.triangles);
        for variant in self.lower.iter_mut().rev() {
            let Some(candidate) = variant else { continue };
            let candidate_points = points(&candidate.triangles);
            if !candidate_points.is_subset(&available)
                || !signature(&candidate.triangles)
                    .is_some_and(|(r, c)| r == rim && c.is_subset(&chords))
            {
                *variant = None;
            } else {
                candidate.local_slots.extend(
                    candidate_points
                        .range(boundary..)
                        .map(|&vertex| vertex - self.base),
                );
                available = candidate_points;
            }
        }
    }

    /// Chords between shared samples that this face uses on two triangles.
    fn chords(&self, boundary: usize) -> Chords {
        let mut once = Chords::new();
        let mut twice = Chords::new();
        for triangle in &self.triangles {
            for i in 0..3 {
                let (a, b) = (triangle.vertices[i], triangle.vertices[(i + 1) % 3]);
                if a < boundary && b < boundary {
                    let pair = (a.min(b), a.max(b));
                    if !once.insert(pair) {
                        twice.insert(pair);
                    }
                }
            }
        }
        twice
    }
}

fn chords_among(chords: &Chords, vertices: &BTreeSet<usize>) -> Chords {
    let mut among = Chords::new();
    for &a in vertices {
        for &(a, b) in chords.range((a, 0)..=(a, usize::MAX)) {
            if vertices.contains(&b) {
                among.insert((a, b));
            }
        }
    }
    among
}

/// Ordered face schedules against one set of body boundary samples.
pub(crate) struct Assembly {
    boundary: usize,
    next: usize,
    facets: usize,
    faces: Vec<FaceResult>,
    prior: Chords,
}

impl Assembly {
    pub(crate) fn new(boundaries: &Boundaries) -> Self {
        let boundary = boundaries.mesh.positions.len();
        Self {
            boundary,
            next: boundary,
            facets: 0,
            faces: Vec::new(),
            prior: Chords::new(),
        }
    }

    /// The faces placed so far, to be placed again behind finer edges.
    pub(crate) fn into_faces(self) -> Vec<FaceResult> {
        self.faces
    }

    pub(crate) fn faces(&self) -> &[FaceResult] {
        &self.faces
    }

    /// Renumbers a face built on fewer boundary samples. The samples it knows
    /// kept their indices, since finer edges only append to them.
    pub(crate) fn renumber(&self, face: &mut FaceResult) {
        let (old, new) = (face.base, self.next);
        // Below its own vertices a face only names samples of the edges.
        let boundary = old;
        let lower = face.lower.iter_mut().flatten().map(|variant| {
            variant.local_slots.clear();
            &mut variant.triangles
        });
        for triangle in std::iter::once(&mut face.triangles).chain(lower).flatten() {
            triangle.vertices = triangle
                .vertices
                .map(|vertex| place_vertex(vertex, boundary, old, new));
        }
        face.base = new;
    }

    /// The index the next face's first own vertex receives.
    pub(crate) fn base(&self) -> usize {
        self.next
    }

    /// Chords between shared samples emitted by the faces placed so far.
    pub(crate) fn prior(&self) -> &Chords {
        &self.prior
    }

    /// Places a face after the earlier ones. Returns false, placing nothing,
    /// when the chords it relied on differ from those emitted so far; the
    /// caller then builds the face again in order. A triangle index outside
    /// the shared samples and the face's own vertices is refused.
    pub(crate) fn push(&mut self, mut result: FaceResult) -> Result<bool, Refusal> {
        if chords_among(&self.prior, &result.shared) != result.relies_on {
            return Ok(false);
        }
        let local = result.base..result.base + result.positions.len();
        if result
            .triangles
            .iter()
            .flat_map(|triangle| triangle.vertices)
            .any(|vertex| vertex >= self.boundary && !local.contains(&vertex))
        {
            return Err(failure(
                "a face mesh references a vertex outside its shared edges and its own samples",
            ));
        }
        self.prior.extend(result.chords(self.boundary));
        result.keep_nested_variants(self.boundary);
        self.next += result.positions.len();
        self.facets += result.triangles.len();
        self.faces.push(result);
        Ok(true)
    }

    /// Counts distinct vertex identities across all physical cells of each face.
    pub(crate) fn point_counts(
        &self,
        level: FaceLevel,
        logical_face: impl Fn(FaceId) -> FaceId,
    ) -> BTreeMap<FaceId, usize> {
        let mut vertices = BTreeMap::<_, BTreeSet<_>>::new();
        let mut base = self.boundary;
        for face in &self.faces {
            let triangles = face
                .variant(level)
                .map_or(face.triangles.as_slice(), |v| &v.triangles);
            let points = vertices.entry(logical_face(face.face)).or_default();
            points.extend(
                triangles
                    .iter()
                    .flat_map(|triangle| triangle.vertices)
                    .map(|vertex| place_vertex(vertex, self.boundary, face.base, base)),
            );
            base += face.positions.len();
        }
        vertices
            .into_iter()
            .map(|(face, points)| (face, points.len()))
            .collect()
    }

    /// Emits the ordered mesh after the shared samples and edge polylines.
    pub(crate) fn finish(self, boundaries: Boundaries) -> (Mesh, MarkLog) {
        self.finish_selected(boundaries, |_| FaceLevel::Proven)
    }

    pub(crate) fn finish_selected(
        self,
        boundaries: Boundaries,
        mut level: impl FnMut(FaceId) -> FaceLevel,
    ) -> (Mesh, MarkLog) {
        let Boundaries {
            mut mesh, marks, ..
        } = boundaries;
        debug_assert_eq!(mesh.positions.len(), self.boundary);
        if self
            .faces
            .iter()
            .all(|face| face.lower.iter().all(Option::is_none))
        {
            mesh.positions.reserve(self.next - self.boundary);
            mesh.triangles.reserve(self.facets);
        }
        mesh.faces.reserve(self.faces.len());
        for mut face in self.faces {
            let base = mesh.positions.len();
            let start = mesh.triangles.len();
            let selected = match level(face.face) {
                FaceLevel::Preview => face.lower[0].take().or_else(|| face.lower[1].take()),
                FaceLevel::Bounded => face.lower[1].take(),
                FaceLevel::Proven => None,
            };
            let mut report = face.report;
            if let Some(variant) = selected {
                report.triangles = 0..variant.triangles.len();
                report.max_chord_error = variant.chord;
                report.max_aspect_ratio = None;
                report.max_angular_deviation = None;
                mesh.positions
                    .extend(variant.local_slots.iter().map(|&slot| face.positions[slot]));
                mesh.triangles
                    .extend(variant.triangles.into_iter().map(|mut triangle| {
                        triangle.vertices = triangle.vertices.map(|vertex| {
                            if vertex < self.boundary {
                                vertex
                            } else {
                                base + variant
                                    .local_slots
                                    .binary_search(&(vertex - face.base))
                                    .expect("planned facet has a retained sample")
                            }
                        });
                        triangle
                    }));
            } else {
                mesh.triangles
                    .extend(face.triangles.into_iter().map(|mut triangle| {
                        triangle.vertices = triangle
                            .vertices
                            .map(|vertex| place_vertex(vertex, self.boundary, face.base, base));
                        triangle
                    }));
                mesh.positions.extend(face.positions);
            }
            report.triangles = start + report.triangles.start..start + report.triangles.end;
            mesh.faces.push(report);
            mesh.unavailable_controls.extend(face.unavailable_controls);
        }
        (mesh, marks)
    }
}

fn place_vertex(vertex: usize, boundary: usize, face_base: usize, body_base: usize) -> usize {
    if vertex < boundary {
        vertex
    } else {
        vertex - face_base + body_base
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use catallax_numbers::Rational;
    use catallax_shapes::Pose;
    use catallax_topology::Model;

    fn face(face: FaceId, base: usize, own: &[[f64; 3]], triangles: &[[usize; 3]]) -> FaceResult {
        FaceResult {
            face,
            base,
            peak: own.len(),
            uncompacted: own.len(),
            positions: own.to_vec(),
            triangles: triangles
                .iter()
                .map(|&vertices| Triangle { vertices, face })
                .collect(),
            lower: [None, None],
            report: FaceMesh {
                face,
                triangles: 0..triangles.len(),
                max_chord_error: Rational::zero(),
                max_aspect_ratio: None,
                max_angular_deviation: None,
            },
            unavailable_controls: Vec::new(),
            shared: [0, 1, 2, 3].into(),
            relies_on: Chords::new(),
        }
    }

    #[test]
    fn assembly_checks_relied_chords_and_relocates_a_face_built_earlier() {
        let mut model = Model::new();
        let body = catallax_topology::block(
            &mut model,
            [1.into(), 1.into(), 1.into()],
            &Pose::identity(),
        )
        .unwrap();
        let faces = model.faces_of_body(body);
        let shared = Boundaries::fixed(
            Mesh {
                positions: vec![[0.0; 3], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]],
                ..Mesh::default()
            },
            BTreeMap::new(),
            BTreeMap::new(),
        );
        let mut assembly = Assembly::new(&shared);
        // Two faces drafted against the same empty prefix, as workers would.
        let first = face(faces[0], 4, &[[5.0; 3]], &[[0, 1, 2], [0, 2, 3]]);
        let second = face(faces[1], 4, &[[6.0; 3]], &[[1, 3, 4]]);
        assert!(assembly.push(first).unwrap());
        assert_eq!(assembly.prior(), &Chords::from([(0, 2)]));
        // The second face was drafted before the first emitted chord 0-2.
        assert!(!assembly.push(second.clone()).unwrap());
        let mut rebuilt = second;
        rebuilt.relies_on = Chords::from([(0, 2)]);
        assert!(assembly.push(rebuilt).unwrap());
        // A vertex of the first face is neither shared nor the third face's own.
        let mut stray = face(faces[2], 6, &[], &[[0, 1, 4]]);
        stray.relies_on = Chords::from([(0, 2)]);
        assert_eq!(
            assembly.push(stray).unwrap_err().code,
            "mesh.precision-or-budget"
        );
        let (mesh, _) = assembly.finish(shared);
        assert_eq!(mesh.positions.len(), 6);
        assert_eq!(mesh.positions[4..], [[5.0; 3], [6.0; 3]]);
        assert_eq!(mesh.triangles[2].vertices, [1, 3, 5]);
        assert_eq!(
            mesh.faces
                .iter()
                .map(|f| f.triangles.clone())
                .collect::<Vec<_>>(),
            [0..2, 2..3]
        );
    }
}
