//! Cuts a face along lines of its own surface.
//!
//! A face that is to be moved may have to be parted first: where the moved
//! surface comes to its axis, where it turns back, or between two places of it
//! that run into each other. On the face itself each of those is a line on
//! which one parameter stands still, and nothing is folded there yet.

use super::*;

/// A line on which one parameter of a surface stands still.
#[derive(Clone, Copy, Debug)]
pub(in crate::tolerant::edit) struct Line {
    /// The parameter that runs along it.
    pub way: usize,
    /// The value of the other.
    pub at: f64,
}

/// What a piece of a boundary is a stretch of.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(in crate::tolerant::edit) enum Whole {
    Edge(usize),
    Line(usize),
}

/// A piece of a boundary.
#[derive(Clone, Copy, Debug)]
pub(in crate::tolerant::edit) struct Stretch {
    pub of: Whole,
    pub range: [f64; 2],
    pub ends: [usize; 2],
}

/// A part of the face.
pub(in crate::tolerant::edit) struct Part {
    /// Its boundaries, along the stretches.
    pub loops: Vec<Vec<Use>>,
    pub points: Vec<usize>,
    /// Points inside it, those with the most room first.
    pub inside: Vec<V>,
}

/// A face in parts.
pub(in crate::tolerant::edit) struct Parted {
    pub stretches: Vec<Stretch>,
    pub parts: Vec<Part>,
}

/// The parts that lines cut a face into. A line that misses the face cuts
/// nothing.
pub(in crate::tolerant::edit) fn parted(
    read: &Read<'_>,
    face: usize,
    lines: &[Line],
    dec: &mut Decider,
) -> Result<Parted, Refusal> {
    let f = &read.solid.faces()[face];
    let surface = &f.surface;
    let mut vertices = read.solid.vertices().to_vec();
    let mut near: BTreeSet<usize> = f.points.iter().copied().collect();
    let mut paves: BTreeMap<usize, Vec<(f64, usize)>> = BTreeMap::new();
    for u in f.loops.iter().flatten() {
        let e = &read.solid.edges()[u.edge];
        near.extend(e.ends);
        paves.insert(
            u.edge,
            vec![(e.range[0], e.ends[0]), (e.range[1], e.ends[1])],
        );
    }
    // Each line's curve with the places on it, each with its corner.
    type Row = Vec<(f64, usize)>;
    let mut curves: Vec<(usize, Arc<Curve>, Row)> = Vec::new();
    for (k, line) in lines.iter().enumerate() {
        dec.charge_work(16)?;
        let Some(curve) = surface.iso(line.way, line.at) else {
            continue;
        };
        let curve = Arc::new(curve);
        let comes_back = surface.turns()[line.way].is_some();
        let (range, closed) = match (&**surface, surface.periods()[line.way]) {
            (_, Some(turn)) => ([0.0, turn], true),
            (Surface::Patch(p), None) => (p.domain()[line.way], comes_back),
            (Surface::Revolution { range, .. }, None) => (*range, comes_back),
            _ => continue,
        };
        let mut at: Vec<(f64, usize)> = Vec::new();
        let mut corner = |p: V, vertices: &mut Vec<Vertex>| -> usize {
            let there = near
                .iter()
                .copied()
                .find(|v| dist(vertices[*v].p, p) <= 4.0 * JOIN + vertices[*v].tol);
            there.unwrap_or_else(|| {
                vertices.push(Vertex { p, tol: 0.0 });
                near.insert(vertices.len() - 1);
                vertices.len() - 1
            })
        };
        for m in meetings(read, face, &curve, range, &|_| false) {
            let v = corner(curve.point(m.at), &mut vertices);
            let row = paves.get_mut(&m.edge).expect("an edge of the face");
            if row.iter().all(|(_, w)| *w != v) {
                row.push((m.on, v));
            }
            if at.iter().all(|(_, w)| *w != v) {
                at.push((m.at, v));
            }
        }
        // Where another line goes the other way across this one.
        for other in lines.iter().filter(|other| other.way != line.way) {
            let v = corner(curve.point(other.at), &mut vertices);
            if at.iter().all(|(_, w)| *w != v) {
                at.push((other.at, v));
            }
        }
        if closed {
            // It begins somewhere.
            let v = corner(curve.point(range[0]), &mut vertices);
            at.retain(|(_, w)| *w != v);
            at.extend(range.map(|t| (t, v)));
        }
        at.sort_by(|a, b| a.0.total_cmp(&b.0));
        curves.push((k, curve, at));
    }
    let mut pieces: Vec<Piece> = Vec::new();
    let mut stretches: Vec<Stretch> = Vec::new();
    let mut parts: Vec<Vec<usize>> = vec![Vec::new(); read.solid.edges().len()];
    for (edge, row) in &mut paves {
        let e = &read.solid.edges()[*edge];
        row.sort_by(|a, b| a.0.total_cmp(&b.0));
        for pair in row.windows(2) {
            let piece = Piece {
                curve: Arc::clone(&e.curve),
                range: [pair[0].0, pair[1].0],
                ends: [pair[0].1, pair[1].1],
                tol: e.tol,
            };
            parts[*edge].push(pieces.len());
            stretches.push(Stretch {
                of: Whole::Edge(*edge),
                range: piece.range,
                ends: piece.ends,
            });
            pieces.push(piece);
        }
    }
    let of_edges = pieces.len();
    let mut inner = Vec::new();
    for (k, curve, at) in curves {
        for pair in at.windows(2) {
            let piece = Piece {
                curve: Arc::clone(&curve),
                range: [pair[0].0, pair[1].0],
                ends: [pair[0].1, pair[1].1],
                tol: 0.0,
            };
            let inside = [0.5, 0.25, 0.75].into_iter().find_map(|s| {
                let p = curve.point(pair[0].0 + s * (pair[1].0 - pair[0].0));
                match read.beside(face, p, CONTACT) {
                    Place::In => Some(true),
                    Place::Out => Some(false),
                    Place::On(_) => None,
                }
            });
            if inside != Some(true) {
                continue;
            }
            inner.push(pieces.len());
            stretches.push(Stretch {
                of: Whole::Line(k),
                range: piece.range,
                ends: piece.ends,
            });
            pieces.push(piece);
        }
    }
    dec.charge_work(4 + 4 * pieces.len() as u64)?;
    let rows: Vec<Vec<Dart>> = f
        .loops
        .iter()
        .map(|row| arrange::darts(row, &parts))
        .collect();
    let found = regions(
        read, 0, face, &rows, &inner, &pieces, of_edges, &vertices, &f.points, true,
    )?;
    let parts = found.iter().map(|region| Part {
        loops: region
            .loops
            .iter()
            .flat_map(|row| simple_loops(row, &pieces))
            .map(|row| {
                let of = |d: &Dart| Use {
                    edge: d.piece,
                    forward: d.forward,
                };
                row.iter().map(of).collect()
            })
            .collect(),
        points: region.points.clone(),
        inside: points_in(read, region),
    });
    Ok(Parted {
        stretches,
        parts: parts.collect(),
    })
}
