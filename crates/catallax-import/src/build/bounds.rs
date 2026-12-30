//! Bounds as an exact build takes them.
//!
//! ISO 10303-42 lets an edge loop pass a vertex twice but gives distinct bounds
//! of a face no common vertex. A file that writes two bounds meeting in a corner
//! means the one loop through it.
//!
//! A cut that a face makes through itself, one edge used once each way, bounds
//! nothing. Writers add one to a closed wall so that one loop goes round it, and
//! some state it as a spline, which no line or circle of the surface equals. Where
//! a cut ends it parts an edge in two, at a corner that is written rounded and that
//! no other face says more of.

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
    let cuts = cuts(bound);
    let surface = (!cuts.is_empty()).then(|| Written::read(&face.surface))??;
    let splines = cuts.iter().all(|cut| match &cut.curve {
        Curve::BSpline(curve) => stays_on(curve, &surface, dec),
        _ => false,
    });
    if !splines {
        return None;
    }
    without_cuts(face, bound)
}

/// The cuts in a bound: the edges it uses once each way.
fn cuts(bound: &FaceLoop) -> Vec<&OrientedEdge> {
    let twice = |a: &&OrientedEdge| {
        let back = |b: &OrientedEdge| b.edge == a.edge && b.forward != a.forward;
        a.forward && bound.edges.iter().any(back)
    };
    bound.edges.iter().filter(twice).collect()
}

/// The loops that the cuts of a bound joined, and the points the cuts ended at that
/// are on none of them.
fn without_cuts(face: &Face, bound: &FaceLoop) -> Option<Vec<FaceLoop>> {
    let cuts = cuts(bound);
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

/// Puts the point that bounds a cone's face on the cone's tip, where its rounded numbers
/// are beside it. No edge ends there, so nothing else of the solid goes by them.
pub(super) fn end_at_tip(face: &mut Face) -> bool {
    if face.loops.iter().all(|bound| bound.vertex.is_none()) {
        return false;
    }
    let Ok(Some(tip)) = super::cone_apex(face) else {
        return false;
    };
    let mut moved = false;
    for point in face
        .loops
        .iter_mut()
        .filter_map(|bound| bound.vertex.as_mut())
    {
        let off = crate::exact::sub(&point.point, &tip).map(|x| x.to_f64_nearest());
        if point.point != tip && off.iter().all(|x| x.abs() <= CUT) {
            point.point.clone_from(&tip);
            moved = true;
        }
    }
    moved
}

/// Takes out the cuts that end at a corner which lies off the edges it parts, and
/// makes one edge again of the two that meet there. The corner is on one curve that
/// goes on through it and on one closed wall, so nothing but the cut put it there,
/// and its rounded numbers say nothing of the solid.
pub(super) fn join_parted(faces: &mut [Face]) -> bool {
    /// The edges that end at a corner, cuts aside, and whether a cut does.
    #[derive(Default)]
    struct Corner {
        edges: BTreeMap<String, OrientedEdge>,
        cut: bool,
    }
    let mut corners: BTreeMap<[Rational; 3], Corner> = BTreeMap::new();
    for bound in faces.iter().flat_map(|face| &face.loops) {
        let cuts: BTreeSet<&str> = cuts(bound).iter().map(|cut| cut.edge.as_str()).collect();
        for edge in &bound.edges {
            for end in [&edge.start, &edge.end] {
                let corner = corners.entry(end.point.clone()).or_default();
                if cuts.contains(edge.edge.as_str()) {
                    corner.cut = true;
                } else {
                    corner.edges.insert(edge.edge.clone(), edge.clone());
                }
            }
        }
    }
    // The edge that arrives at each such corner and the one that leaves it.
    let mut parted: BTreeMap<[Rational; 3], [OrientedEdge; 2]> = BTreeMap::new();
    for (point, corner) in corners {
        let mut edges = corner.edges.into_values();
        let (Some(a), Some(b), None) = (edges.next(), edges.next(), edges.next()) else {
            continue;
        };
        let (a, b) = if a.end.point == point { (a, b) } else { (b, a) };
        let through = a.end.point == point
            && b.start.point == point
            && a.start.point != point
            && b.end.point != point
            && a.curve == b.curve
            && a.curve_same_sense == b.curve_same_sense;
        if corner.cut && through && !super::on_written_curve(&a.curve, &point) {
            parted.insert(point, [a, b]);
        }
    }
    if parted.is_empty() {
        return false;
    }
    let ends_there = |bound: &FaceLoop| {
        let mut ends = cuts(bound)
            .into_iter()
            .flat_map(|cut| [&cut.start, &cut.end]);
        ends.any(|end| parted.contains_key(&end.point))
    };
    let opened = |face: &Face| {
        let parts = face.loops.iter().map(|bound| {
            if ends_there(bound) {
                without_cuts(face, bound)
            } else {
                Some(vec![bound.clone()])
            }
        });
        Some(parts.collect::<Option<Vec<_>>>()?.concat())
    };
    let Some(loops) = faces.iter().map(opened).collect::<Option<Vec<_>>>() else {
        return false;
    };
    for (face, loops) in faces.iter_mut().zip(loops) {
        face.loops = loops;
    }
    // An edge that is parted more than once is joined one corner at a time.
    let mut now: BTreeMap<String, OrientedEdge> = BTreeMap::new();
    let mut into: BTreeMap<String, String> = BTreeMap::new();
    for [a, b] in parted.into_values() {
        let kept = |edge: &OrientedEdge| {
            let mut name = &edge.edge;
            while let Some(next) = into.get(name) {
                name = next;
            }
            name.clone()
        };
        let (first, second) = (kept(&a), kept(&b));
        if first == second {
            continue;
        }
        let start = now.get(&first).unwrap_or(&a).start.clone();
        let end = now.get(&second).unwrap_or(&b).end.clone();
        now.insert(
            first.clone(),
            OrientedEdge {
                start,
                end,
                edge: first.clone(),
                ..a
            },
        );
        into.insert(second, first);
    }
    for bound in faces.iter_mut().flat_map(|face| &mut face.loops) {
        bound.edges.retain(|edge| !into.contains_key(&edge.edge));
        for edge in &mut bound.edges {
            if let Some(whole) = now.get(&edge.edge) {
                *edge = OrientedEdge {
                    forward: edge.forward,
                    ..whole.clone()
                };
            }
        }
    }
    true
}
