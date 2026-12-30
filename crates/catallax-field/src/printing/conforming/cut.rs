//! The mesh inside each tetrahedron.
//!
//! The pattern and the part of the body that follows no grid line are interpolated
//! apart, so that the edge between them stays an edge. Each is linear in a tetrahedron.
//! What is left of a face of the grid depends on the values at its three corners only,
//! so the tetrahedra on both sides cut it alike.
use super::*;

/// A mesh vertex by where it is on the grid.
#[derive(Clone, Copy, PartialEq, Eq, Hash, Debug)]
pub(super) enum Spot {
    Corner(u64),
    /// The zero of one of the two functions on an edge.
    Edge(u64, u64, usize),
    /// Where both functions are zero on a face.
    Face([u64; 3]),
}

/// The least share of an edge between the zeros of the two functions on it.
const APART: f64 = 1.0 / 32.0;

/// Where each function is zero between two grid vertices with these values.
fn zeros(x: [f64; 2], y: [f64; 2]) -> [Option<f64>; 2] {
    [0, 1].map(|k| {
        ((x[k] < 0.0) != (y[k] < 0.0)).then(|| (x[k] / (x[k] - y[k])).clamp(CLEAR, 1.0 - CLEAR))
    })
}
/// Moves the pattern's zero away from the other one, which itself moves only to make room
/// at an end.
fn apart(zeros: [Option<f64>; 2]) -> [Option<f64>; 2] {
    match zeros {
        [Some(s), Some(t)] if (s - t).abs() < APART => {
            if s <= t {
                let t = t.max(CLEAR + APART);
                [Some(t - APART), Some(t)]
            } else {
                let t = t.min(1.0 - CLEAR - APART);
                [Some(t + APART), Some(t)]
            }
        }
        zeros => zeros,
    }
}

fn unpack(key: u64) -> Fine {
    [42, 21, 0].map(|shift| ((key >> shift & 0x1f_ffff) as i64) - (1 << 20))
}

/// What is left of a grid face.
#[derive(Default)]
struct Outline {
    /// The polygon where both functions are negative.
    kept: Vec<Spot>,
    /// The pieces of its boundary on each function's zero line.
    sides: [Vec<[Spot; 2]>; 2],
}

impl Mesher<'_, '_> {
    /// The pattern's and the other surfaces' values at a grid vertex.
    pub(super) fn values(&mut self, v: Fine) -> [f64; 2] {
        let key = pack(v);
        if let Some(&values) = self.values.get(&key) {
            return values;
        }
        let p = self.grid.point(v);
        let mut pattern = self.pattern_value(p);
        if let Pattern::Lattice(beams) = &self.pattern {
            // Where the error has to be smaller, so are the cells and what they swell.
            pattern -= beams.swell * self.share(v);
        }
        let region = &self.region;
        let values = [
            pattern,
            region
                .rest
                .as_ref()
                .map_or(f64::NEG_INFINITY, |n| n.value(&region.atoms, pattern, p)),
        ];
        self.values.insert(key, values);
        values
    }

    /// Where each function is zero on an edge, as a share of the way between its ends in
    /// the order of their keys. The zeros keep clear of the ends and of each other.
    fn shares(&mut self, a: u64, b: u64) -> [Option<f64>; 2] {
        apart(zeros(self.values(unpack(a)), self.values(unpack(b))))
    }
    /// How far each function's zeros on a tetrahedron's edges are moved.
    pub(super) fn parted(&mut self, tetra: &[Fine; 4]) -> [f64; 2] {
        let mut most = [0.0f64; 2];
        for i in 0..4 {
            for j in 0..i {
                let found = zeros(self.values(tetra[i]), self.values(tetra[j]));
                let moved = apart(found);
                if moved == found {
                    continue;
                }
                let edge = length(sub(self.grid.point(tetra[i]), self.grid.point(tetra[j])));
                for (k, most) in most.iter_mut().enumerate() {
                    if let (Some(s), Some(t)) = (found[k], moved[k]) {
                        *most = most.max(edge * (s - t).abs());
                    }
                }
            }
        }
        most
    }

    fn place_of(&mut self, spot: Spot) -> V {
        match spot {
            Spot::Corner(a) => self.grid.point(unpack(a)),
            Spot::Edge(a, b, k) => {
                let share = self.shares(a, b)[k].expect("a zero on this edge");
                let p = self.grid.point(unpack(a));
                add(p, mul(sub(self.grid.point(unpack(b)), p), share))
            }
            Spot::Face(corners) => {
                let p = corners.map(|c| self.grid.point(unpack(c)));
                // Both lines by their two ends, in the shares of the second and third corner.
                let mut ends = [[[0.0; 2]; 2]; 2];
                let mut count = [0usize; 2];
                for (i, j) in [(0, 1), (0, 2), (1, 2)] {
                    let shares = self.shares(corners[i], corners[j]);
                    for k in 0..2 {
                        if let Some(t) = shares[k] {
                            let mut at = [0.0; 2];
                            if i > 0 {
                                at[i - 1] += 1.0 - t;
                            }
                            at[j - 1] += t;
                            ends[k][count[k]] = at;
                            count[k] += 1;
                        }
                    }
                }
                let [[a, b], [c, d]] = ends;
                let turn = |u: [f64; 2], v: [f64; 2]| u[0] * v[1] - u[1] * v[0];
                let less = |u: [f64; 2], v: [f64; 2]| [u[0] - v[0], u[1] - v[1]];
                let (along, other) = (less(b, a), less(d, c));
                let share = (turn(less(c, a), other) / turn(along, other)).clamp(0.0, 1.0);
                let at = [a[0] + along[0] * share, a[1] + along[1] * share];
                add(
                    p[0],
                    add(mul(sub(p[1], p[0]), at[0]), mul(sub(p[2], p[0]), at[1])),
                )
            }
        }
    }

    /// Follows the edges of a grid face and keeps what both functions leave.
    fn outline(&mut self, mut face: [u64; 3]) -> Outline {
        face.sort_unstable();
        let mut out = Outline::default();
        // The ends of the kept parts of the face's edges, as places in the polygon, with
        // the function that is zero there and whether the way goes in.
        let mut ends: Vec<(usize, usize, bool)> = Vec::new();
        for (i, j) in [(0, 1), (1, 2), (2, 0)] {
            let [a, b] = [face[i.min(j)], face[i.max(j)]];
            let mut state = self.values(unpack(face[i])).map(|v| v < 0.0);
            if state == [true; 2] {
                out.kept.push(Spot::Corner(face[i]));
            }
            let mut zeros: Vec<(f64, usize)> = self
                .shares(a, b)
                .into_iter()
                .enumerate()
                .filter_map(|(k, t)| Some((if i < j { t? } else { 1.0 - t? }, k)))
                .collect();
            zeros.sort_by(|x, y| x.0.total_cmp(&y.0));
            for (_, k) in zeros {
                state[k] = !state[k];
                if state[1 - k] {
                    ends.push((out.kept.len(), k, state[k]));
                    out.kept.push(Spot::Edge(a, b, k));
                }
            }
        }
        // Between a way out and the next way in the polygon follows the zero lines.
        let mut turns = Vec::new();
        for (n, &(at, k, inward)) in ends.iter().enumerate() {
            if inward {
                continue;
            }
            let (to, l, _) = ends[(n + 1) % ends.len()];
            let (from, to) = (out.kept[at], out.kept[to]);
            if k == l {
                out.sides[k].push([from, to]);
            } else {
                let both = Spot::Face(face);
                out.sides[k].push([from, both]);
                out.sides[l].push([both, to]);
                turns.push((at + 1, both));
            }
        }
        for (at, both) in turns.into_iter().rev() {
            out.kept.insert(at, both);
        }
        out
    }

    /// Each function's surface in a tetrahedron as a polygon, or `None` if the two
    /// zeros cross it in more than one line.
    pub(super) fn patches(&mut self, tetra: &[Fine; 4]) -> Option<[Vec<Spot>; 2]> {
        let mut sides: [Vec<[Spot; 2]>; 2] = Default::default();
        let mut both = Vec::new();
        for skip in 0..4 {
            let face: [u64; 3] = std::array::from_fn(|i| pack(tetra[i + usize::from(i >= skip)]));
            let outline = self.outline(face);
            for (all, own) in sides.iter_mut().zip(outline.sides) {
                both.extend(own.iter().flatten().filter(|s| matches!(s, Spot::Face(_))));
                all.extend(own);
            }
        }
        let mut lines: Vec<Spot> = Vec::new();
        for spot in both {
            if !lines.contains(&spot) {
                lines.push(spot);
            }
        }
        match lines[..] {
            [] => (),
            [a, b] => sides.iter_mut().for_each(|s| s.push([a, b])),
            _ => return None,
        }
        let mut patches: [Vec<Spot>; 2] = Default::default();
        for (patch, mut sides) in patches.iter_mut().zip(sides) {
            let Some([first, mut last]) = sides.pop() else {
                continue;
            };
            patch.push(first);
            while last != first {
                patch.push(last);
                let next = sides.iter().position(|s| s.contains(&last))?;
                let [a, b] = sides.swap_remove(next);
                last = if a == last { b } else { a };
            }
            if !sides.is_empty() || patch.len() < 3 {
                return None;
            }
        }
        Some(patches)
    }

    /// The surface inside one tetrahedron.
    pub(super) fn cut(&mut self, tetra: &[Fine; 4]) -> Result<(), Refusal> {
        let values = tetra.map(|v| self.values(v));
        if (0..2).any(|k| values.iter().all(|v| v[k] >= 0.0))
            || values.iter().all(|v| v[0] < 0.0 && v[1] < 0.0)
        {
            return Ok(());
        }
        let patches = self.patches(tetra).ok_or_else(|| {
            refusal(
                "field.print-topology",
                "two surfaces of the body meet more than once in a print cell",
            )
        })?;
        for (k, patch) in patches.into_iter().enumerate() {
            if patch.is_empty() {
                continue;
            }
            let mut out = [0.0; 3];
            let inside = values.iter().filter(|v| v[k] < 0.0).count() as f64;
            for (v, value) in tetra.iter().zip(values) {
                let share = if value[k] < 0.0 {
                    -1.0 / inside
                } else {
                    1.0 / (4.0 - inside)
                };
                out = add(out, mul(self.grid.point(*v), share));
            }
            self.polygon(&patch, out)?;
        }
        Ok(())
    }

    fn vertex(&mut self, spot: Spot) -> Result<usize, Refusal> {
        if let Some(&id) = self.vertices.get(&spot) {
            return Ok(id);
        }
        if self.mesh.positions.len() >= self.options.max_vertices {
            return Err(refusal("field.print-budget", "print vertex limit reached"));
        }
        let p = self.place_of(spot);
        let id = self.mesh.positions.len();
        self.places.push(p);
        self.mesh
            .positions
            .push(self.region.place(p).map(|x| x as f32));
        self.vertices.insert(spot, id);
        Ok(id)
    }
    /// Adds a convex polygon turned towards `out`, given in the grid's frame.
    fn polygon(&mut self, spots: &[Spot], out: V) -> Result<(), Refusal> {
        let mut ids = Vec::with_capacity(spots.len());
        for &spot in spots {
            ids.push(self.vertex(spot)?);
        }
        // Newell's normal of the whole polygon turns all its facets one way.
        let mut normal = [0.0; 3];
        for i in 0..ids.len() {
            let (a, b) = (
                sub(self.places[ids[i]], self.places[ids[0]]),
                sub(self.places[ids[(i + 1) % ids.len()]], self.places[ids[0]]),
            );
            normal = add(normal, cross(a, b));
        }
        if (dot(normal, out) < 0.0) != self.region.mirrored {
            ids.reverse();
        }
        for i in 1..ids.len() - 1 {
            self.mesh.triangles.push([ids[0], ids[i], ids[i + 1]]);
        }
        Ok(())
    }

    /// What is left of an aligned face that ends the body.
    pub(super) fn close(
        &mut self,
        tetra: &[Fine; 4],
        cube: Cube,
        own: Tree,
    ) -> Result<(), Refusal> {
        for axis in 0..3 {
            for end in 0..2 {
                let line = cube[axis] + end;
                if self.grid.axes[axis].faces.binary_search(&line).is_err() {
                    continue;
                }
                let face: Vec<Fine> = tetra
                    .iter()
                    .copied()
                    .filter(|v| v[axis] == i64::from(line) * FINE)
                    .collect();
                let [a, b, c] = face[..] else { continue };
                let mut beyond = cube;
                beyond[axis] += 2 * end - 1;
                let other = self.region.reduced(self.grid.slab(beyond));
                if own == other {
                    continue;
                }
                let spots = self.outline([a, b, c].map(pack)).kept;
                let mut out = [0.0; 3];
                out[axis] = f64::from(2 * end - 1);
                if spots.len() >= 3 {
                    self.polygon(&spots, out)?;
                }
            }
        }
        Ok(())
    }
}
