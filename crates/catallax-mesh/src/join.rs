//! Meshes that stay meshes in 32 bit numbers.
//!
//! An STL, a 3D PDF and the screen hold a corner as three 32 bit numbers. An edge
//! read from a file ends a last digit past a quarter turn, and the mesh then has
//! two corners there, 1e-12 mm apart, that are one corner in such numbers. What
//! hangs on them is a triangle without area, or a side without length.
//!
//! [`join`] takes such corners for one, drops the triangles that go with them, and
//! gives the flat ones that are left to their neighbour over the longest side. No
//! side is opened: every side keeps the triangle on its other hand.

use std::{
    collections::{BTreeMap, BTreeSet},
    ops::{Bound, Range},
};

use catallax_numbers::Rational;

use crate::{Mesh, MeshControl, PreviewMesh, Triangle, UnavailableControl};

type P = [f64; 3];

/// What joining did to a mesh.
struct Change {
    /// The most a corner was moved by, or a flat triangle gave up, in millimetres.
    moved: f64,
    /// Each face, and whether it was touched.
    faces: Vec<(Range<usize>, bool)>,
    /// Whether each polyline was touched.
    lines: Vec<bool>,
}

fn sub(a: P, b: P) -> P {
    std::array::from_fn(|i| a[i] - b[i])
}

fn size(a: P) -> f64 {
    libm::sqrt(a.iter().map(|x| x * x).sum())
}

/// How far apart 32 bit numbers are at a place, along its largest coordinate.
fn spacing(p: P) -> f64 {
    let far = p.iter().fold(0.0f64, |far, x| far.max(x.abs())) as f32;
    f64::from(far.next_up()) - f64::from(far)
}

/// Whether two corners are one: the same in 32 bit numbers, or so close that only
/// the last digit before such a number changes tells them apart.
fn one(a: P, b: P) -> bool {
    let [x, y] = [a, b].map(|p| p.map(|v| v as f32));
    let apart = sub(a, b).iter().fold(0.0f64, |most, x| most.max(x.abs()));
    x.iter().zip(y).all(|(x, y)| (x - y).abs() <= 0.0) || apart <= 1e-3 * spacing(a)
}

/// Whether a triangle has no area in 32 bit numbers.
fn flat(corners: [P; 3]) -> bool {
    let short = corners.map(|p| p.map(|v| f64::from(v as f32)));
    normal(short).iter().all(|x| *x == 0.0)
}

fn normal([a, b, c]: [P; 3]) -> P {
    let (u, v) = (sub(b, a), sub(c, a));
    [
        u[1] * v[2] - u[2] * v[1],
        u[2] * v[0] - u[0] * v[2],
        u[0] * v[1] - u[1] * v[0],
    ]
}

fn root(into: &mut [usize], mut at: usize) -> usize {
    while into[at] != at {
        into[at] = into[into[at]];
        at = into[at];
    }
    at
}

fn sides(corners: [usize; 3]) -> [(usize, usize); 3] {
    let [a, b, c] = corners;
    [(a, b), (b, c), (c, a)]
}

/// How many sides lack their other hand, how many are used twice one way, and at how
/// many two triangles lie on each other, as the two sheets of a plate do that has lost
/// its thickness.
fn faults(triangles: &[Corners], at: &[P]) -> [usize; 3] {
    let mut uses = BTreeMap::<(usize, usize), (usize, Option<P>)>::new();
    for t in triangles {
        let corners = t.at.map(|v| at[v]);
        let normal = (!flat(corners)).then(|| normal(corners));
        for side in sides(t.at) {
            uses.entry(side).or_insert((0, normal)).0 += 1;
        }
    }
    let mut found = [0; 3];
    for (&(a, b), &(n, normal)) in &uses {
        let other = uses.get(&(b, a));
        found[0] += n.saturating_sub(other.map_or(0, |(n, _)| *n));
        found[1] += n - 1;
        if let (Some(x), Some((_, Some(y)))) = (normal, other) {
            let along: f64 = x.iter().zip(y).map(|(x, y)| x * y).sum();
            found[2] += usize::from(along < -(1.0 - 1e-9) * size(x) * size(*y));
        }
    }
    found
}

#[derive(Clone, Copy)]
struct Corners {
    /// The places of its corners.
    at: [usize; 3],
    /// Its corners among the mesh's positions.
    own: [usize; 3],
    face: usize,
}

/// A polyline's vertices, ordered by labels that stay ordered when a corner is
/// inserted between two others, and where each of its edges is.
struct LineIndex {
    rows: Vec<BTreeMap<u128, usize>>,
    edges: BTreeMap<(usize, usize), BTreeSet<(usize, u128)>>,
}

impl LineIndex {
    fn key(a: usize, b: usize) -> (usize, usize) {
        (a.min(b), a.max(b))
    }

    fn new(rows: Vec<Vec<usize>>, place: &[usize]) -> Self {
        let mut indexed = Vec::with_capacity(rows.len());
        let mut edges = BTreeMap::<(usize, usize), BTreeSet<(usize, u128)>>::new();
        for (row_index, row) in rows.into_iter().enumerate() {
            let mut nodes = BTreeMap::new();
            for (position, &own) in row.iter().enumerate() {
                nodes.insert((position as u128) << 64, own);
            }
            let mut before: Option<(u128, usize)> = None;
            for (&label, &own) in &nodes {
                if let Some((before_label, before_own)) = before {
                    let key = Self::key(place[before_own], place[own]);
                    edges
                        .entry(key)
                        .or_default()
                        .insert((row_index, before_label));
                }
                before = Some((label, own));
            }
            indexed.push(nodes);
        }
        Self {
            rows: indexed,
            edges,
        }
    }

    /// The first occurrence of the side in each line, lines in order.
    fn matching(&self, a: usize, c: usize) -> Vec<(usize, u128)> {
        let mut found = Vec::new();
        if let Some(edges) = self.edges.get(&Self::key(a, c)) {
            let mut last_row = None;
            for &(row, label) in edges {
                if last_row != Some(row) {
                    found.push((row, label));
                    last_row = Some(row);
                }
            }
        }
        found
    }

    fn relabel(&mut self, row_index: usize, place: &[usize]) {
        let old: Vec<(u128, usize)> = self.rows[row_index]
            .iter()
            .map(|(&label, &own)| (label, own))
            .collect();
        let mut empty = Vec::new();
        for side in old.windows(2) {
            let key = Self::key(place[side[0].1], place[side[1].1]);
            if let Some(edges) = self.edges.get_mut(&key) {
                edges.remove(&(row_index, side[0].0));
                if edges.is_empty() {
                    empty.push(key);
                }
            }
        }
        for key in empty {
            self.edges.remove(&key);
        }
        let mut nodes = BTreeMap::new();
        for (position, (_, own)) in old.into_iter().enumerate() {
            nodes.insert((position as u128) << 64, own);
        }
        let mut before: Option<(u128, usize)> = None;
        for (&label, &own) in &nodes {
            if let Some((before_label, before_own)) = before {
                let key = Self::key(place[before_own], place[own]);
                self.edges
                    .entry(key)
                    .or_default()
                    .insert((row_index, before_label));
            }
            before = Some((label, own));
        }
        self.rows[row_index] = nodes;
    }

    /// Inserts `own` after the vertex at `label` in `row`, splitting the edge
    /// that starts there.
    fn insert(&mut self, row_index: usize, label: u128, own: usize, place: &[usize]) {
        let mut label = label;
        let (left, right, new_label) = loop {
            let (left, right, next) = {
                let row = &self.rows[row_index];
                let left = *row.get(&label).expect("the edge's first corner");
                let (&next, &right) = row
                    .range((Bound::Excluded(label), Bound::Unbounded))
                    .next()
                    .expect("the edge's second corner");
                (left, right, next)
            };
            if next - label > 1 {
                break (left, right, label + (next - label) / 2);
            }
            let position = self.rows[row_index]
                .keys()
                .take_while(|&&key| key < label)
                .count();
            let left_label = (position as u128) << 64;
            self.relabel(row_index, place);
            label = left_label;
        };
        let old = Self::key(place[left], place[right]);
        if let Some(edges) = self.edges.get_mut(&old) {
            edges.remove(&(row_index, label));
            if edges.is_empty() {
                self.edges.remove(&old);
            }
        }
        self.rows[row_index].insert(new_label, own);
        let left_new = Self::key(place[left], place[own]);
        self.edges
            .entry(left_new)
            .or_default()
            .insert((row_index, label));
        let new_right = Self::key(place[own], place[right]);
        self.edges
            .entry(new_right)
            .or_default()
            .insert((row_index, new_label));
    }

    fn into_rows(self) -> Vec<Vec<usize>> {
        self.rows
            .into_iter()
            .map(|row| row.into_values().collect())
            .collect()
    }
}

/// Takes corners that are one in 32 bit numbers for one, and leaves no triangle
/// without area. Nothing where the mesh has none, or where it would not stay as
/// closed as it is: two sheets of a wall thinner than those numbers tell apart
/// are not joined. `shared` says that faces share their corners, so that two at one
/// place are two; a display can list a corner for each face that has it.
fn join<F: Clone>(
    positions: &mut Vec<P>,
    triangles: &mut Vec<Triangle<F>>,
    faces: &[(F, Range<usize>)],
    lines: &mut [&mut Vec<usize>],
    shared: bool,
) -> Option<Change> {
    let clean = triangles.iter().all(|t| {
        let [a, b, c] = t.vertices.map(|v| positions[v]);
        !(one(a, b) || one(b, c) || one(c, a) || flat([a, b, c]))
    });
    if clean {
        return None;
    }
    let mut end = 0;
    for (_, range) in faces {
        if range.start != end || range.end < end {
            return None;
        }
        end = range.end;
    }
    if end != triangles.len() {
        return None;
    }
    let mut places = BTreeMap::new();
    let mut first = Vec::new();
    let place: Vec<usize> = (positions.iter().enumerate())
        .map(|(i, p)| {
            let key = (p.map(|v| (v + 0.0).to_bits()), if shared { i } else { 0 });
            *places.entry(key).or_insert_with(|| {
                first.push(i);
                first.len() - 1
            })
        })
        .collect();
    let at: Vec<P> = first.iter().map(|i| positions[*i]).collect();
    let mut net: Vec<Corners> = Vec::with_capacity(triangles.len());
    for (face, (_, range)) in faces.iter().enumerate() {
        net.extend(triangles[range.clone()].iter().map(|t| Corners {
            at: t.vertices.map(|v| place[v]),
            own: t.vertices,
            face,
        }));
    }
    let folded = |t: &Corners| sides(t.at).iter().any(|(a, b)| a == b);
    let mut touched = vec![false; faces.len()];
    for t in net.iter().filter(|t| folded(t)) {
        touched[t.face] = true;
    }
    net.retain(|t| !folded(t));
    let before = faults(&net, &at);

    // Join along sides, the shortest first. The corner listed first stays.
    let mut into: Vec<usize> = (0..at.len()).collect();
    loop {
        let mut pairs = Vec::new();
        for (a, b) in net.iter().flat_map(|t| sides(t.at)) {
            let (a, b) = (root(&mut into, a), root(&mut into, b));
            if a != b && one(at[a.min(b)], at[a.max(b)]) {
                pairs.push((size(sub(at[a], at[b])), a.min(b), a.max(b)));
            }
        }
        if pairs.is_empty() {
            break;
        }
        pairs.sort_by(|x, y| x.0.total_cmp(&y.0).then((x.1, x.2).cmp(&(y.1, y.2))));
        for (_, a, b) in pairs {
            let (a, b) = (root(&mut into, a), root(&mut into, b));
            if a != b && one(at[a.min(b)], at[a.max(b)]) {
                into[a.max(b)] = a.min(b);
            }
        }
    }
    let mut moved = 0.0f64;
    let mut joined = vec![false; at.len()];
    for i in 0..at.len() {
        let to = root(&mut into, i);
        if to != i {
            moved = moved.max(size(sub(at[i], at[to])));
            (joined[i], joined[to]) = (true, true);
        }
    }
    let mut renamed = |own: usize| {
        let to = root(&mut into, place[own]);
        (to, if joined[place[own]] { first[to] } else { own })
    };
    for t in &mut net {
        if t.at.iter().any(|v| joined[*v]) {
            touched[t.face] = true;
        }
        for k in 0..3 {
            (t.at[k], t.own[k]) = renamed(t.own[k]);
        }
    }
    let mut rows: Vec<Vec<usize>> = Vec::with_capacity(lines.len());
    let mut bent = vec![false; lines.len()];
    for (row, bent) in lines.iter().zip(&mut bent) {
        let mut new: Vec<usize> = Vec::with_capacity(row.len());
        for &own in row.iter() {
            *bent |= joined[place[own]];
            let (_, own) = renamed(own);
            if !(joined[place[own]] && new.last() == Some(&own)) {
                new.push(own);
            }
        }
        // An edge no longer than the numbers tell apart is its one corner.
        if new.len() == 1 && row.len() > 1 {
            new.push(new[0]);
        }
        rows.push(new);
    }
    net.retain(|t| !folded(t));
    // A flat triangle that is left has its middle corner on its longest side. The
    // neighbour over that side takes the corner in, and the two cover what the
    // neighbour covered.
    let mut over = BTreeMap::new();
    for (i, t) in net.iter().enumerate() {
        for side in sides(t.at) {
            // A side used twice one way has no one neighbour.
            over.entry(side)
                .and_modify(|i| *i = usize::MAX)
                .or_insert(i);
        }
    }
    let is_flat = |t: &Corners| flat(t.at.map(|v| at[v]));
    let mut pending: Vec<usize> = (0..net.len()).filter(|i| is_flat(&net[*i])).collect();
    let mut plain_rows = Some(rows);
    let mut indexed = None;
    if !pending.is_empty() {
        let rows = plain_rows.take().expect("plain lines");
        indexed = Some(LineIndex::new(rows, &place));
    }
    let mut steps = 4 * net.len();
    while let Some(i) = pending.pop() {
        let t = net[i];
        if steps == 0 || !is_flat(&t) {
            continue;
        }
        steps -= 1;
        let long = |k: usize| size(sub(at[t.at[k]], at[t.at[(k + 1) % 3]]));
        let k = (0..3)
            .max_by(|x, y| long(*x).total_cmp(&long(*y)))
            .expect("three sides");
        // The longest side runs from c to a, and b is between.
        let [c, a, b] = [0, 1, 2].map(|j| (t.at[(k + j) % 3], t.own[(k + j) % 3]));
        let Some(&other) = over.get(&(a.0, c.0)).filter(|i| **i != usize::MAX) else {
            continue;
        };
        let n = net[other];
        let j = (0..3).find(|j| n.at[*j] == a.0).expect("its own side");
        let own = |j: usize| (n.at[j % 3], n.own[j % 3]);
        let (from, to, d) = (own(j), own(j + 1), own(j + 2));
        if d.0 == b.0 || over.contains_key(&(b.0, d.0)) || over.contains_key(&(d.0, b.0)) {
            continue;
        }
        let across = sub(at[b.0], at[a.0]);
        let along = sub(at[c.0], at[a.0]);
        let share = across.iter().zip(along).map(|(x, y)| x * y).sum::<f64>() / size(along).powi(2);
        moved = moved.max(size(std::array::from_fn(|i| across[i] - share * along[i])));
        for side in sides(t.at).into_iter().chain(sides(n.at)) {
            over.remove(&side);
        }
        touched[t.face] = true;
        touched[n.face] = true;
        let made = |x: (usize, usize), y: (usize, usize)| Corners {
            at: [x.0, y.0, d.0],
            own: [x.1, y.1, d.1],
            face: n.face,
        };
        net[i] = made(from, b);
        net[other] = made(b, to);
        for i in [i, other] {
            for side in sides(net[i].at) {
                over.insert(side, i);
            }
            if is_flat(&net[i]) {
                pending.push(i);
            }
        }
        let index = indexed.as_mut().expect("flat lines are indexed");
        for (row, label) in index.matching(a.0, c.0) {
            index.insert(row, label, b.1, &place);
            bent[row] = true;
        }
    }
    let rows = match indexed {
        Some(index) => index.into_rows(),
        None => plain_rows.expect("plain lines"),
    };
    let after = faults(&net, &at);
    if after
        .iter()
        .zip(before)
        .any(|(after, before)| *after > before)
    {
        return None;
    }

    net.sort_by_key(|t| t.face);
    let mut used = vec![usize::MAX; positions.len()];
    for v in net
        .iter()
        .flat_map(|t| t.own)
        .chain(rows.iter().flatten().copied())
    {
        used[v] = 0;
    }
    let mut kept = Vec::with_capacity(positions.len());
    for (new, p) in used.iter_mut().zip(positions.iter()) {
        if *new == 0 {
            *new = kept.len();
            kept.push(*p);
        }
    }
    let mut found = Vec::with_capacity(faces.len());
    let mut from = 0;
    for (face, touched) in touched.into_iter().enumerate() {
        let to = from + net[from..].partition_point(|t| t.face == face);
        found.push((from..to, touched));
        from = to;
    }
    *triangles = net
        .iter()
        .map(|t| Triangle {
            vertices: t.own.map(|v| used[v]),
            face: faces[t.face].0.clone(),
        })
        .collect();
    for (line, row) in lines.iter_mut().zip(rows) {
        **line = row.into_iter().map(|v| used[v]).collect();
    }
    *positions = kept;
    Some(Change {
        moved,
        faces: found,
        lines: bent,
    })
}

impl Mesh {
    /// The mesh with no two neighbouring corners and no triangle that a file of 32
    /// bit numbers takes for less, and its bounds with what that moved. Nothing where
    /// it is so already.
    pub(crate) fn joined(&self) -> Option<Self> {
        let mut mesh = self.clone();
        let faces: Vec<_> = (mesh.faces.iter())
            .map(|face| (face.face, face.triangles.clone()))
            .collect();
        let mut lines: Vec<_> = mesh.edges.iter_mut().map(|e| &mut e.vertices).collect();
        let change = join(
            &mut mesh.positions,
            &mut mesh.triangles,
            &faces,
            &mut lines,
            true,
        )?;
        for t in &mut mesh.triangles {
            let low = (0..3)
                .min_by_key(|k| t.vertices[*k])
                .expect("three corners");
            t.vertices.rotate_left(low);
        }
        let moved = Rational::from_f64_exact(change.moved * (1.0 + 1e-9))?;
        for (face, (range, touched)) in mesh.faces.iter_mut().zip(change.faces) {
            face.triangles = range;
            if !touched {
                continue;
            }
            face.max_chord_error = &face.max_chord_error + &moved;
            // What was proved of its facets was proved of other ones.
            face.max_aspect_ratio = None;
            if face.max_angular_deviation.take().is_some() {
                mesh.unavailable_controls.push(UnavailableControl {
                    face: face.face,
                    control: MeshControl::AngularDeviation,
                    reason: "corners closer than a 32 bit number tells apart were joined",
                });
            }
        }
        for (edge, touched) in mesh.edges.iter_mut().zip(change.lines) {
            if touched {
                edge.max_chord_error = &edge.max_chord_error + &moved;
            }
        }
        Some(mesh)
    }

    /// Whether every bound is within what was asked for.
    pub(crate) fn within(&self, most: &Rational) -> bool {
        (self.faces.iter().map(|face| &face.max_chord_error))
            .chain(self.edges.iter().map(|edge| &edge.max_chord_error))
            .all(|error| error <= most)
    }

    /// What joining can move a corner by: a few times what 32 bit numbers are apart
    /// at the farthest one.
    pub(crate) fn joining_room(&self) -> Option<Rational> {
        let far = self
            .positions
            .iter()
            .map(|p| spacing(*p))
            .fold(0.0, f64::max);
        Rational::from_f64_exact(4.0 * far)
    }
}

impl<F: Clone, E> PreviewMesh<F, E> {
    /// As [`Mesh::joined`], for a display, which states no bound.
    pub(crate) fn joined(mut self) -> Self {
        let faces: Vec<_> = (self.faces.iter())
            .map(|face| (face.face.clone(), face.triangles.clone()))
            .collect();
        let mut lines: Vec<_> = self.edges.iter_mut().map(|e| &mut e.vertices).collect();
        let change = join(
            &mut self.positions,
            &mut self.triangles,
            &faces,
            &mut lines,
            false,
        );
        for (face, (range, _)) in
            (self.faces.iter_mut()).zip(change.into_iter().flat_map(|c| c.faces))
        {
            face.triangles = range;
        }
        self
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    type Named = (Vec<P>, Vec<Triangle<u8>>, Vec<(u8, Range<usize>)>);

    /// A box of 3 x 2 x 1 with one corner listed twice, a hair apart, and a point on
    /// an edge of its lid that only the lid's side of it knows.
    fn dented() -> Named {
        let at = |x: f64, y: f64, z: f64| [10.0 + x, 20.0 + y, 30.0 + z];
        let positions = vec![
            at(0., 0., 0.),
            at(3., 0., 0.),
            at(3., 2., 0.),
            at(0., 2., 0.),
            at(0., 0., 1.),
            at(3., 0., 1.),
            at(3., 2., 1.),
            at(0., 2., 1.),
            at(3. + 1e-12, 2., 1.),
            at(1., 0., 1.),
        ];
        // The lid, then the front, then the rest.
        let lid = [[4, 9, 7], [9, 5, 6], [9, 6, 7], [6, 8, 7], [4, 5, 9]];
        let front = [[0, 1, 5], [0, 5, 4]];
        let rest = [
            [0, 3, 2],
            [0, 2, 1],
            [1, 2, 8],
            [1, 8, 6],
            [1, 6, 5],
            [2, 3, 7],
            [2, 7, 8],
            [3, 0, 4],
            [3, 4, 7],
        ];
        let mut triangles = Vec::new();
        let mut faces = Vec::new();
        for (name, rows) in [(0, &lid[..]), (1, &front[..]), (2, &rest[..])] {
            let start = triangles.len();
            triangles.extend(rows.iter().map(|&vertices| Triangle {
                vertices,
                face: name,
            }));
            faces.push((name, start..triangles.len()));
        }
        (positions, triangles, faces)
    }

    fn volume(positions: &[P], triangles: &[Triangle<u8>]) -> f64 {
        let six: f64 = triangles
            .iter()
            .map(|t| {
                let [a, b, c] = t.vertices.map(|v| sub(positions[v], positions[0]));
                a[0] * (b[1] * c[2] - b[2] * c[1])
                    + a[1] * (b[2] * c[0] - b[0] * c[2])
                    + a[2] * (b[0] * c[1] - b[1] * c[0])
            })
            .sum();
        six / 6.0
    }

    #[test]
    fn twin_corners_and_flat_triangles_go_and_the_box_stays_closed() {
        let (mut positions, mut triangles, faces) = dented();
        // The lid's front edge, and the edge at the twin corner.
        let (mut front, mut short) = (vec![4, 5], vec![6, 8]);
        let change = join(
            &mut positions,
            &mut triangles,
            &faces,
            &mut [&mut front, &mut short],
            true,
        )
        .expect("a twin and a flat triangle");
        assert_eq!(positions.len(), 9);
        assert!(
            (0.9e-12..1.1e-12).contains(&change.moved),
            "{}",
            change.moved
        );
        assert!((volume(&positions, &triangles) - 6.0).abs() < 1e-9);
        let mut uses = BTreeMap::new();
        for t in &triangles {
            assert!(!flat(t.vertices.map(|v| positions[v])), "{t:?}");
            for side in sides(t.vertices) {
                *uses.entry(side).or_insert(0) += 1;
            }
        }
        for ((a, b), n) in &uses {
            assert_eq!((*n, uses.get(&(*b, *a))), (1, Some(&1)));
        }
        // The front face took the point in, on the edge that both faces have.
        let counts: Vec<usize> = change.faces.iter().map(|(range, _)| range.len()).collect();
        assert_eq!(counts, [3, 3, 8]);
        assert_eq!(front.len(), 3);
        assert_eq!(short[0], short[1]);
        // Nothing is left to do.
        let faces: Vec<_> = (faces.iter().zip(&change.faces))
            .map(|((name, _), (range, _))| (*name, range.clone()))
            .collect();
        assert!(join(&mut positions, &mut triangles, &faces, &mut [], true).is_none());
    }

    /// A plate thinner than 32 bit numbers tell apart keeps its two sides.
    #[test]
    fn a_plate_too_thin_for_the_numbers_is_left_as_it_is() {
        let (mut positions, mut triangles, faces) = dented();
        for p in &mut positions {
            p[2] = 30.0 + (p[2] - 30.0) * 1e-9;
        }
        let before = triangles.clone();
        assert!(join(&mut positions, &mut triangles, &faces, &mut [], true).is_none());
        assert_eq!(triangles, before);
    }
}
