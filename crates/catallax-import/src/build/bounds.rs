//! Bounds as an exact build takes them.
//!
//! ISO 10303-42 lets an edge loop pass a vertex twice but gives distinct bounds
//! of a face no common vertex. A file that writes two bounds meeting in a corner
//! means the one loop through it.
//!
//! A cut that a face makes through itself, one edge used once each way, bounds
//! nothing. Writers add one to a closed wall so that one loop goes round it, and
//! some state it as a spline, which no line or circle of the surface equals.

use std::collections::{BTreeMap, BTreeSet};

use catallax_numbers::{Ball, Decider, Rational};

use super::fit::Written;
use crate::recognize::StepSplineCurve;
use crate::{Curve, Face, FaceLoop, OrientedEdge, Vertex};

/// How far a cut may lie off its surface and still be a cut in it, in
/// millimetres. Writers state theirs to within this.
const CUT: f64 = 1e-7;

fn start(edge: &OrientedEdge) -> &Vertex {
    if edge.forward { &edge.start } else { &edge.end }
}

/// The loop's uses in travel order, with the bound's orientation folded in.
fn walk(boundary: &FaceLoop) -> Vec<OrientedEdge> {
    if boundary.orientation {
        boundary.edges.clone()
    } else {
        boundary
            .edges
            .iter()
            .rev()
            .map(|edge| OrientedEdge {
                forward: !edge.forward,
                ..edge.clone()
            })
            .collect()
    }
}

fn root(parent: &mut [usize], mut bound: usize) -> usize {
    while parent[bound] != bound {
        parent[bound] = parent[parent[bound]];
        bound = parent[bound];
    }
    bound
}

/// Joins bounds of one face that touch at one vertex into one loop through
/// that vertex twice: along the first bound to the vertex, round the second
/// from the vertex back to it, then on along the first. The face keeps the
/// same side of every use. This applies only where every touch is two
/// passes of two different bounds and the bounds touch as a tree. Two bounds
/// touching twice, or a ring of bounds, cut the face in two, and three
/// passes at one vertex leave the pairing open. Such faces stay as written.
pub(super) fn join_touching(face: &mut Face) -> bool {
    let bounds: Vec<usize> = (0..face.loops.len())
        .filter(|&i| !face.loops[i].edges.is_empty())
        .collect();
    if bounds.len() < 2 {
        return false;
    }
    let walks: Vec<Vec<OrientedEdge>> = bounds.iter().map(|&i| walk(&face.loops[i])).collect();
    let mut passes: BTreeMap<&[Rational; 3], Vec<(usize, usize)>> = BTreeMap::new();
    for (w, uses) in walks.iter().enumerate() {
        for (k, edge) in uses.iter().enumerate() {
            passes.entry(&start(edge).point).or_default().push((w, k));
        }
    }
    let mut parent: Vec<usize> = (0..walks.len()).collect();
    let mut partner = BTreeMap::new();
    let mut touched = false;
    for at in passes.values() {
        if at.iter().all(|pass| pass.0 == at[0].0) {
            // A bound through one of its own vertices twice touches no other.
            continue;
        }
        let &[a, b] = at.as_slice() else {
            return false;
        };
        let (ra, rb) = (root(&mut parent, a.0), root(&mut parent, b.0));
        if ra == rb {
            return false;
        }
        parent[rb] = ra;
        partner.insert(a, b);
        partner.insert(b, a);
        touched = true;
    }
    if !touched {
        return false;
    }
    // Per joined set: the bound that stays (the outer bound where there is
    // one, else the first) and its members.
    let mut sets: BTreeMap<usize, (usize, Vec<usize>)> = BTreeMap::new();
    for w in 0..walks.len() {
        let r = root(&mut parent, w);
        let set = sets.entry(r).or_insert((w, Vec::new()));
        if face.loops[bounds[w]].outer && !face.loops[bounds[set.0]].outer {
            set.0 = w;
        }
        set.1.push(w);
    }
    let mut joined: BTreeMap<usize, FaceLoop> = BTreeMap::new();
    let mut gone = BTreeSet::new();
    for (stay, members) in sets.into_values() {
        if members.len() < 2 {
            continue;
        }
        let mut uses = Vec::new();
        let mut visited = BTreeSet::from([stay]);
        let mut stack = vec![(stay, 0usize, 0usize)];
        while let Some((w, from, mut done)) = stack.pop() {
            let n = walks[w].len();
            while done < n {
                let at = (w, (from + done) % n);
                if let Some(&(other, position)) = partner.get(&at)
                    && visited.insert(other)
                {
                    stack.push((w, from, done));
                    stack.push((other, position, 0));
                    break;
                }
                uses.push(walks[w][at.1].clone());
                done += 1;
            }
        }
        let Some(first) = uses
            .iter()
            .position(|edge| passes[&start(edge).point].len() == 1)
        else {
            return false;
        };
        uses.rotate_left(first);
        let outer = members.iter().any(|&w| face.loops[bounds[w]].outer);
        gone.extend(members.iter().filter(|&&w| w != stay).map(|&w| bounds[w]));
        joined.insert(
            bounds[stay],
            FaceLoop {
                outer,
                orientation: true,
                edges: uses,
                vertex: None,
            },
        );
    }
    let loops = std::mem::take(&mut face.loops);
    face.loops = loops
        .into_iter()
        .enumerate()
        .filter(|(i, _)| !gone.contains(i))
        .map(|(i, boundary)| joined.remove(&i).unwrap_or(boundary))
        .collect();
    true
}

/// Whether a spline stays on a surface. A piece of degree p on a surface of degree
/// k is settled by kp + 1 places. A ring has degree 4 and the others at most 2.
fn stays_on(curve: &StepSplineCurve, surface: &Written, dec: &Decider) -> bool {
    let Ok(curve) = curve.geometry.to_curve(&mut crate::request::decider()) else {
        return false;
    };
    let places = 4 * curve.degree() as i64 + 1;
    curve.spans().all(|(_, [low, high])| {
        (0..=places).all(|k| {
            let part = Rational::from_ratio(k, places).expect("some places");
            let t = low + &(&(high - low) * &part);
            curve
                .evaluate(&Ball::from_rational(&t, 64), dec)
                .is_ok_and(|p| surface.off(p.map(|x| x.mid().to_f64_nearest())).abs() <= CUT)
        })
    })
}

/// Takes the cuts that are written as splines out of a face on a flat, a round, a
/// cone, a ball or a ring. What is left of the bound is the loops it joined, and
/// a cut that ended at a pole or an apex leaves that point as a bound.
pub(super) fn open_cuts(face: &mut Face, dec: &Decider) -> bool {
    let mut opened = false;
    let mut loops = Vec::new();
    for bound in &face.loops {
        match opened_bound(face, bound, dec) {
            Some(parts) => {
                opened = true;
                loops.extend(parts);
            }
            None => loops.push(bound.clone()),
        }
    }
    if opened {
        face.loops = loops;
    }
    opened
}

fn opened_bound(face: &Face, bound: &FaceLoop, dec: &Decider) -> Option<Vec<FaceLoop>> {
    let cuts: Vec<&OrientedEdge> = bound
        .edges
        .iter()
        .filter(|a| {
            let back = |b: &&OrientedEdge| b.edge == a.edge && b.forward != a.forward;
            a.forward && bound.edges.iter().any(|b| back(&b))
        })
        .collect();
    let surface = (!cuts.is_empty()).then(|| Written::read(&face.surface))??;
    let splines = cuts.iter().all(|cut| match &cut.curve {
        Curve::BSpline(curve) => stays_on(curve, &surface, dec),
        _ => false,
    });
    if !splines {
        return None;
    }
    let chains = super::chains(&face.name, bound.orientation, &bound.edges).ok()?;
    let ends: Vec<&Vertex> = cuts.iter().flat_map(|cut| [&cut.start, &cut.end]).collect();
    let poles = ends.iter().filter(|end| {
        let same = |other: &Vertex| other.point == end.point;
        ends.iter().filter(|other| same(other)).count() == 1
            && !chains
                .iter()
                .flatten()
                .any(|(edge, _)| same(&edge.start) || same(&edge.end))
    });
    let rims = chains.iter().map(|chain| FaceLoop {
        outer: false,
        orientation: true,
        edges: chain
            .iter()
            .map(|&(edge, forward)| OrientedEdge {
                forward,
                ..edge.clone()
            })
            .collect(),
        vertex: None,
    });
    let poles = poles.map(|&pole| FaceLoop {
        outer: false,
        orientation: true,
        edges: Vec::new(),
        vertex: Some(pole.clone()),
    });
    let mut parts: Vec<FaceLoop> = rims.chain(poles).collect();
    parts.first_mut()?.outer = bound.outer;
    Some(parts)
}
