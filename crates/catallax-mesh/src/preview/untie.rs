//! Draws a face whose boundary crosses itself by less than the drawing can show.
//!
//! An edge lies off its face by up to what the file states for it. Where two edges
//! of a face run closer together than that, as in the thin end between two that
//! touch, they can cross on the surface though they do not in space. No finer edge
//! cures it: the chords are right, and the crossing is the file's.
//!
//! The two are drawn as touching there. The face gets a point of its own where they
//! cross, and both chords run through it. Between two crossings the edges have
//! changed sides, so the flap between them is on the wrong hand of both, and it is
//! drawn facing back. How often the boundary goes round a place says which it is:
//! once on the face, not at all beside it, and once backwards on a flap (the winding
//! number, as in `shell.rs`). The face across an edge still has the whole chord, so
//! a thin triangle joins that to its two pieces. Every side is then run as
//! often one way as the other, whatever crosses, and the body stays closed.
//!
//! A flap wider than the chord target is no such thing: the boundary goes wrong, and
//! the face is refused.
use std::collections::BTreeMap;

use catallax_numbers::{Decider, Refusal};
use spade::{
    CdtEdge, Triangulation,
    handles::{DirectedEdgeHandle, FixedVertexHandle},
};

use super::{
    imported::{Cdt, Node, SurfaceSamples, insert, push},
    region::failure,
};
use crate::{PreviewMesh, PreviewOptions};

type Uv = [f64; 2];
type Side<'a> = DirectedEdgeHandle<'a, Node, (), CdtEdge<()>, ()>;
/// A place of the chart by the lines of its grid, on which every sum is exact.
type Place = [i64; 2];

/// How often cuts are looked for. A crossing is put on the grid, which can move a
/// chord over another point next to it.
const ROUNDS: u32 = 32;

/// A boundary's chords with a point wherever two of them met.
pub(super) struct Untied {
    /// How often the boundary runs each side from the lower of its two vertices to
    /// the higher, less how often it runs back, with the face on its left.
    runs: BTreeMap<[usize; 2], i32>,
    /// The triangles between each chord that was cut and its pieces, turned as those
    /// of a face that the boundary has on its left.
    pub fill: Vec<[usize; 3]>,
}

/// Twice the area to the left of the way from one place over the others and back.
fn turn(a: Place, b: Place, c: Place) -> i128 {
    let [u, v] = [b, c].map(|p| [0, 1].map(|i| i128::from(p[i]) - i128::from(a[i])));
    u[0] * v[1] - u[1] * v[0]
}

/// Whether a place is on the way between two others.
fn between([a, b]: [Place; 2], c: Place) -> bool {
    c != a
        && c != b
        && turn(a, b, c) == 0
        && (0..2).all(|i| (a[i].min(b[i])..=a[i].max(b[i])).contains(&c[i]))
}

/// Triangulates the boundaries of a face whose chords cross.
pub(super) fn untie(
    loops: &[Vec<Node>],
    (carrier, grid): (&impl SurfaceSamples, Uv),
    mesh: &mut PreviewMesh<String, String>,
    options: &PreviewOptions,
    dec: &mut Decider,
) -> Result<(Cdt, Untied), Refusal> {
    #[expect(clippy::cast_possible_truncation)]
    let place =
        |uv: Uv| -> Place { std::array::from_fn(|axis| (uv[axis] / grid[axis]).round() as i64) };
    let mut known: BTreeMap<Place, Node> = BTreeMap::new();
    for node in loops.iter().flatten() {
        known.entry(place(node.uv)).or_insert(*node);
    }
    // The widest boundary runs round the face and the others round its holes. Each
    // is taken the way that keeps the face on its left.
    let areas: Vec<i128> = loops
        .iter()
        .map(|ring| {
            let places: Vec<Place> = ring.iter().map(|node| place(node.uv)).collect();
            places
                .windows(2)
                .map(|pair| turn(places[0], pair[0], pair[1]))
                .sum()
        })
        .collect();
    let outer = (0..loops.len()).max_by_key(|&i| (areas[i].abs(), std::cmp::Reverse(i)));
    let mut paths: Vec<Vec<Node>> = Vec::new();
    for (i, ring) in loops.iter().enumerate() {
        let along = (areas[i] > 0) == (Some(i) == outer);
        for (j, &from) in ring.iter().enumerate() {
            let to = ring[(j + 1) % ring.len()];
            paths.push(if along {
                vec![from, to]
            } else {
                vec![to, from]
            });
        }
    }
    let mut round = 0;
    while cut(
        &mut paths,
        &mut known,
        (&place, carrier, grid),
        mesh,
        options,
        dec,
    )? {
        round += 1;
        if round == ROUNDS {
            return Err(failure("the face's boundary crosses itself"));
        }
    }
    // Far points first: see `region::draw`.
    let nodes: Vec<Node> = known.values().copied().collect();
    let mut cdt = Cdt::new();
    let mut at: BTreeMap<Place, FixedVertexHandle> = BTreeMap::new();
    let mut stride = nodes.len().next_power_of_two();
    let mut add = |node: Node, cdt: &mut Cdt| -> Result<(), Refusal> {
        at.insert(place(node.uv), insert(cdt, node)?);
        Ok(())
    };
    add(nodes[0], &mut cdt)?;
    while stride > 1 {
        for i in (stride / 2..nodes.len()).step_by(stride) {
            add(nodes[i], &mut cdt)?;
        }
        stride /= 2;
    }
    let mut runs: BTreeMap<[usize; 2], i32> = BTreeMap::new();
    for pair in paths.iter().flat_map(|path| path.windows(2)) {
        let [a, b] = [pair[0], pair[1]].map(|node| at[&place(node.uv)]);
        if a == b {
            continue;
        }
        if cdt.can_add_constraint(a, b) {
            cdt.add_constraint(a, b);
        }
        if cdt
            .get_edge_from_neighbors(a, b)
            .is_none_or(|side| !side.is_constraint_edge())
        {
            return Err(failure("the face's boundary crosses itself"));
        }
        let [a, b] = [a.index(), b.index()];
        *runs.entry([a.min(b), a.max(b)]).or_default() += if a < b { 1 } else { -1 };
    }
    let mut fill = Vec::new();
    for path in &paths {
        let [first, last] = [path[0].mesh, path[path.len() - 1].mesh];
        if path.len() == 3 {
            fill.push([first, last, path[1].mesh]);
        } else if path.len() > 3 {
            // Round a point of its own. From an end of the chord, the sides between two
            // triangles could be sides of the face's own as well.
            let [a, b] = [first, last].map(|end| mesh.positions[end]);
            let middle = std::array::from_fn(|axis| (a[axis] + b[axis]) * 0.5);
            let middle = push(mesh, middle, options)?;
            fill.push([middle, first, last]);
            fill.extend(
                path.windows(2)
                    .map(|pair| [middle, pair[1].mesh, pair[0].mesh]),
            );
        }
    }
    fill.retain(|[a, b, c]| a != b && b != c && c != a);
    Ok((cdt, Untied { runs, fill }))
}

/// Cuts every chord where another meets it. Whether any did.
fn cut<C: SurfaceSamples>(
    paths: &mut [Vec<Node>],
    known: &mut BTreeMap<Place, Node>,
    (place, carrier, grid): (&impl Fn(Uv) -> Place, &C, Uv),
    mesh: &mut PreviewMesh<String, String>,
    options: &PreviewOptions,
    dec: &mut Decider,
) -> Result<bool, Refusal> {
    let mut sides: Vec<([Place; 2], [usize; 2])> = Vec::new();
    for (i, path) in paths.iter().enumerate() {
        for (j, pair) in path.windows(2).enumerate() {
            sides.push(([place(pair[0].uv), place(pair[1].uv)], [i, j]));
        }
    }
    sides.retain(|(ends, _)| ends[0] != ends[1]);
    let span = |ends: &[Place; 2], axis: usize| {
        [
            ends[0][axis].min(ends[1][axis]),
            ends[0][axis].max(ends[1][axis]),
        ]
    };
    sides.sort_unstable_by_key(|(ends, at)| (span(ends, 0), *at));
    let mut cuts: BTreeMap<[usize; 2], Vec<Node>> = BTreeMap::new();
    let mut tests = 0;
    for (i, (p, at)) in sides.iter().enumerate() {
        let next = sides[i + 1..].iter();
        for (q, other) in next.take_while(|(q, _)| span(q, 0)[0] <= span(p, 0)[1]) {
            tests += 1;
            let [a, b] = [span(p, 1), span(q, 1)];
            if a[0] > b[1] || b[0] > a[1] {
                continue;
            }
            let mut met = p.iter().any(|end| q.contains(end));
            for (side, at, ends) in [(p, at, q), (q, other, p)] {
                for end in ends.iter().filter(|end| between(*side, **end)) {
                    cuts.entry(*at).or_default().push(known[end]);
                    met = true;
                }
            }
            if met {
                continue;
            }
            let [from, to] = q.map(|end| turn(p[0], p[1], end));
            let [low, high] = p.map(|end| turn(q[0], q[1], end));
            if from.signum() * to.signum() >= 0 || low.signum() * high.signum() >= 0 {
                continue;
            }
            // The place on `p` where `q` crosses it, on the grid.
            let part = low as f64 / (low - high) as f64;
            let uv: Uv = std::array::from_fn(|axis| {
                (p[0][axis] as f64 + (p[1][axis] - p[0][axis]) as f64 * part).round() * grid[axis]
            });
            let meet = place(uv);
            let node = match known.get(&meet) {
                Some(node) => *node,
                None => {
                    let point = carrier.position(uv, dec)?;
                    let node = Node {
                        uv,
                        mesh: push(mesh, point, options)?,
                    };
                    known.insert(meet, node);
                    node
                }
            };
            for (side, at) in [(p, at), (q, other)] {
                if !side.contains(&meet) {
                    cuts.entry(*at).or_default().push(node);
                }
            }
        }
    }
    dec.charge_traversal(tests + sides.len() as u64)?;
    let any = !cuts.is_empty();
    // From the last piece of a path on, as each cut moves those behind it.
    for ([i, j], mut nodes) in cuts.into_iter().rev() {
        let [from, to] = [paths[i][j], paths[i][j + 1]].map(|node| place(node.uv));
        let along = |node: &Node| -> i128 {
            let at = place(node.uv);
            (0..2)
                .map(|axis| {
                    let [way, gone] =
                        [to, at].map(|p| i128::from(p[axis]) - i128::from(from[axis]));
                    way * gone
                })
                .sum()
        };
        nodes.sort_by_key(along);
        nodes.dedup_by_key(|node| place(node.uv));
        paths[i].splice(j + 1..j + 1, nodes);
    }
    Ok(any)
}

impl Untied {
    /// How often the boundary goes round each triangle, by its place.
    pub(super) fn turns(&self, cdt: &Cdt) -> Vec<i32> {
        let mut turns: Vec<Option<i32>> = vec![None; cdt.num_all_faces()];
        let mut queue = Vec::new();
        // The boundary goes round nothing outside every triangle.
        for side in cdt.convex_hull() {
            let within = side.rev();
            if let Some(triangle) = within.face().as_inner()
                && turns[triangle.index()].is_none()
            {
                turns[triangle.index()] = Some(self.along(within));
                queue.push(triangle.fix());
            }
        }
        while let Some(triangle) = queue.pop() {
            let here = turns[triangle.index()].unwrap_or(0);
            for side in cdt.face(triangle).adjacent_edges() {
                if let Some(next) = side.rev().face().as_inner()
                    && turns[next.index()].is_none()
                {
                    turns[next.index()] = Some(here - self.along(side));
                    queue.push(next.fix());
                }
            }
        }
        turns.into_iter().map(|turns| turns.unwrap_or(0)).collect()
    }

    /// How often the boundary runs a side the way it is given, less how often back.
    fn along(&self, side: Side<'_>) -> i32 {
        let [a, b] = [side.from(), side.to()].map(|node| node.index());
        let runs = self.runs.get(&[a.min(b), a.max(b)]).copied().unwrap_or(0);
        if a < b { runs } else { -runs }
    }
}
