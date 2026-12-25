//! Judges a written result against the two bodies it was made from.
//!
//! The Boolean finds contacts, cuts faces and sorts their parts. Each of
//! those can go wrong and still give a closed body. This module trusts none
//! of it. It takes the bytes that were written, reads them with the reader
//! every opened file goes through, and asks two things of that body.
//!
//! - **Shape.** Every edge is used twice, once each way, and every boundary
//!   closes. A boundary passes each corner once. In the parameters of its
//!   surface every boundary of a face closes, one goes round the face and the
//!   others round holes ("BRepCheck_Wire::Closed2d", "BRepCheck_Face::ClassifyWires").
//!   Two boundaries of a face come nearer than corners are joined at only at
//!   a corner both end at
//!   (OpenCASCADE's "BRepCheck_Wire::SelfIntersect" and
//!   "BRepCheck_Face::IntersectWires"; Jackson, "Boundary representation
//!   modelling with local tolerances", 1995: where two edges' tubes meet,
//!   the meeting holds a vertex of both).
//! - **Membership.** A Boolean of bodies is a Boolean of intervals along any
//!   line. Lines are placed from the two inputs alone: through points of
//!   their faces where a face of the one is near a face of the other, closest
//!   together where the two faces are nearest, and through the box they
//!   share. Along each the body read back must be what the operation gives.
//!
//! Nothing here reads what the Boolean recorded: no corner, no shared curve,
//! no part of a face and no class.

use std::collections::BTreeSet;

use catallax_numbers::{Decider, Refusal};

use super::boolean::{JOIN, Kind};
use super::bound::pieces;
use super::geom::{Bounds, Uv, V, add, along, cross, dist, mid, mul, unit};
use super::read;
use super::solid::{Pass, Place, Read, Solid, depth, refuse};
use crate::tolerant::admission;

fn failed(detail: impl Into<String>) -> Refusal {
    refuse("tolerant.gate", detail)
}

fn place(p: V) -> String {
    format!("({:.4}, {:.4}, {:.4})", p[0], p[1], p[2])
}

/// What one judgement read, for stating its cost.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(crate) struct Judged {
    /// Pairs of boundary edges of one face that were proved apart or met at
    /// a shared corner.
    pub pairs: usize,
    /// Points of the inputs' faces that a line was put through.
    pub spots: usize,
    /// Lines that every body was read along.
    pub lines: usize,
}

/// The body a written file holds, as the reader of opened files reads it:
/// every solid of the file, with each edge and corner measured against its
/// faces.
pub(super) fn read_back(bytes: &[u8], dec: &mut Decider) -> Result<Solid, Refusal> {
    let solid = catallax_numbers::Ball::with_series_reciprocals(|| read_bytes(bytes, dec))?;
    // What the file says its edges and corners are off by at the most.
    let stated = crate::recorded::recorded_tolerance(bytes)
        .map_or(0.0, |recorded| recorded.tolerance_mm.to_f64_nearest());
    for e in &solid.edges {
        for k in 0..2 {
            let (p, v) = (e.curve.point(e.range[k]), &solid.vertices[e.ends[k]]);
            if dist(p, v.p) > 1.5 * stated + JOIN {
                return Err(failed(format!(
                    "an edge of the written file ends {:.1e} mm from its corner near {}, and the file states {stated:.1e}",
                    dist(p, v.p),
                    place(v.p)
                )));
            }
        }
    }
    Ok(solid)
}

fn read_bytes(bytes: &[u8], dec: &mut Decider) -> Result<Solid, Refusal> {
    let sha256 = crate::sha256_hex(bytes);
    let (parsed, source, angles) =
        admission::prepare(bytes, &sha256, Default::default(), dec).map_err(super::from_import)?;
    let mut all = Solid::default();
    for body in source.bodies() {
        let body = body.materialize(dec).map_err(super::from_import)?;
        let mut solid = read::source_body(
            &body,
            &parsed,
            source.mm_per_unit(),
            &angles,
            &|_| Vec::new(),
            dec,
        )?;
        solid.measure(&|_| true, dec)?;
        all.append(&solid);
    }
    Ok(all)
}

/// Writes a result, reads the bytes back and judges that body against the two
/// bodies the result was made from. Where nothing is left there is nothing to
/// write, and the inputs are judged against no body.
pub(super) fn judge(
    inputs: [&Solid; 2],
    kind: Kind,
    result: Option<&Solid>,
    dec: &mut Decider,
) -> Result<Judged, Refusal> {
    let mut judged = Judged::default();
    let back = match result {
        Some(result) => {
            let written = super::write::step(result, dec)?;
            written_outlines(&written.outlines, result.tolerance())?;
            let back = read_back(&written.bytes, dec)?;
            if back.faces.len() != result.faces.len() {
                return Err(failed(format!(
                    "the written file reads back with {} faces for {}",
                    back.faces.len(),
                    result.faces.len()
                )));
            }
            Some(back)
        }
        None => None,
    };
    if let Some(back) = &back {
        shape(back, &mut judged, dec)?;
    }
    let [a, b] = [Read::new(inputs[0], dec)?, Read::new(inputs[1], dec)?];
    let read = match &back {
        Some(back) => Some(Read::new(back, dec)?),
        None => None,
    };
    membership([&a, &b], kind, read.as_ref(), &mut judged, dec)?;
    Ok(judged)
}

/// The boundaries of every face that is not flat, as the writer put them in
/// the parameters of the face's surface: each closes there, one goes round
/// the face with the face on its left and the others go round holes. A
/// reader that works in those parameters takes the face from them.
fn written_outlines(outlines: &[super::write::Outline], tol: f64) -> Result<(), Refusal> {
    for outline in outlines {
        if outline.rows.is_empty() {
            continue;
        }
        let sign = if outline.same { 1.0 } else { -1.0 };
        let mut outer = 0;
        for row in &outline.rows {
            // The path as a reader follows it: each use on the turn that
            // carries on from the use before, since a place on a closed
            // surface has its parameters on any turn.
            let mut path: Vec<Uv> = Vec::new();
            let mut shift = [0.0; 2];
            let mut free = false;
            for (at, poles) in row {
                let Some(start) = at.first() else { continue };
                if let Some(last) = path.last().copied() {
                    if !free && !poles[0] {
                        for i in 0..2 {
                            if let Some(turn) = outline.periods[i] {
                                shift[i] = ((last[i] - start[i]) / turn).round() * turn;
                            }
                            let apart = (last[i] - start[i] - shift[i]).abs() * outline.scale[i];
                            if apart > 4.0 * tol + 1e-5 {
                                return Err(failed(
                                    "a boundary of a face is written broken in the parameters of its surface",
                                ));
                            }
                        }
                    } else {
                        // Past a pole the path is where it was written.
                        shift = [0.0; 2];
                    }
                }
                path.extend(at.iter().map(|p| [p[0] + shift[0], p[1] + shift[1]]));
                free = poles[1];
            }
            // Round to the start: the path closes there, or at a pole.
            let closes = match (path.first(), path.last(), row.first()) {
                (Some(first), Some(last), Some((_, poles))) => {
                    free || poles[0]
                        || (0..2).all(|i| {
                            (last[i] - first[i]).abs() * outline.scale[i] <= 4.0 * tol + 1e-5
                        })
                }
                _ => true,
            };
            if !closes {
                return Err(failed(
                    "a boundary of a face is written open in the parameters of its surface",
                ));
            }
            let mut area = 0.0;
            for m in 0..path.len() {
                let (a, b) = (path[m], path[(m + 1) % path.len()]);
                area += 0.5 * (a[0] * b[1] - a[1] * b[0]);
            }
            if sign * area > 0.0 {
                outer += 1;
            }
        }
        if outer != 1 {
            return Err(failed(if outer == 0 {
                "no boundary of a face is written round it in the parameters of its surface"
            } else {
                "two boundaries of a face are written round it in the parameters of its surface"
            }));
        }
    }
    Ok(())
}

/// The shape rules of a body as it was read.
pub(super) fn shape(solid: &Solid, judged: &mut Judged, dec: &mut Decider) -> Result<(), Refusal> {
    solid
        .check_closed()
        .map_err(|why| failed(format!("the written body is not closed: {why}")))?;
    let read = Read::new(solid, dec)?;
    for face in 0..solid.faces.len() {
        simple(solid, &read, face)?;
        super::outline::outlined(solid, face).map_err(|why| {
            let f = &solid.faces[face];
            let p = match f.loops.iter().flatten().next() {
                Some(u) => {
                    let e = &solid.edges[u.edge];
                    e.curve.point(e.middle())
                }
                None => f.surface.point([0.0, 0.0]),
            };
            failed(format!("{why} near {}", place(p)))
        })?;
        apart(solid, &read, face, judged, dec)?;
    }
    Ok(())
}

/// Every boundary of a face passes each corner once. A seam is travelled both
/// ways, so its two ends are met twice.
fn simple(solid: &Solid, read: &Read<'_>, face: usize) -> Result<(), Refusal> {
    for row in &solid.faces[face].loops {
        let mut seen: Vec<usize> = Vec::new();
        for (k, u) in row.iter().enumerate() {
            let before = row[(k + row.len() - 1) % row.len()];
            if read.is_seam(face, u.edge) || read.is_seam(face, before.edge) {
                continue;
            }
            let v = solid.run(*u)[0];
            if seen.contains(&v) {
                return Err(failed(format!(
                    "a boundary of a face passes twice through the corner near {}",
                    place(solid.vertices[v].p)
                )));
            }
            seen.push(v);
        }
    }
    Ok(())
}

/// A part of an edge as a rational Bezier curve, and where on the edge it is,
/// counted in the edge's pieces.
#[derive(Clone, Debug)]
struct Part {
    controls: Vec<[f64; 4]>,
    span: [f64; 2],
}

impl Part {
    /// A box round the part: a rational Bezier curve with weights above zero
    /// lies in the hull of its control points.
    fn hull(&self) -> Bounds {
        let mut bounds = Bounds::EMPTY;
        for c in &self.controls {
            bounds.take([c[0] / c[3], c[1] / c[3], c[2] / c[3]]);
        }
        bounds
    }

    fn halves(&self) -> [Self; 2] {
        let mut now = self.controls.clone();
        let (mut low, mut high) = (Vec::new(), Vec::new());
        while !now.is_empty() {
            low.push(now[0]);
            high.push(now[now.len() - 1]);
            now = now
                .windows(2)
                .map(|w| std::array::from_fn(|k| 0.5 * (w[0][k] + w[1][k])))
                .collect();
        }
        high.reverse();
        let middle = 0.5 * (self.span[0] + self.span[1]);
        [
            Self {
                controls: low,
                span: [self.span[0], middle],
            },
            Self {
                controls: high,
                span: [middle, self.span[1]],
            },
        ]
    }
}

/// The parts of an edge, or nothing for a curve with no such form.
fn parts(solid: &Solid, edge: usize) -> Option<Vec<Part>> {
    let e = &solid.edges[edge];
    let all = pieces(&e.curve, e.range)?;
    if all.iter().flatten().any(|c| c[3] <= 0.0) {
        return None;
    }
    Some(
        all.into_iter()
            .enumerate()
            .map(|(k, controls)| Part {
                controls,
                span: [k as f64, k as f64 + 1.0],
            })
            .collect(),
    )
}

/// How many places two edges may be near each other at before they count as
/// running along each other.
const PLACES: usize = 200_000;

/// The places where two edges come within a distance of each other: each a
/// stretch of the one and a stretch of the other, both shorter than half the
/// distance. Every other pair of stretches is proved farther apart by the
/// boxes round them. "None" where there are too many to be touches.
///
/// A box says "near" for a pair that is up to a few sizes of a stretch apart,
/// so at the rim of a meeting some pairs are told near and their neighbours
/// not. Each place therefore says whether it is near at half the distance
/// too: a meeting is taken from the places near at the whole distance, and
/// counts where one of them is near at half.
fn near(a: &[Part], b: &[Part], reach: f64) -> Option<Vec<([[f64; 2]; 2], V, bool)>> {
    let mut out = Vec::new();
    let mut stack: Vec<(Part, Part)> = Vec::new();
    for x in a {
        for y in b {
            stack.push((x.clone(), y.clone()));
        }
    }
    while let Some((x, y)) = stack.pop() {
        let (hx, hy) = (x.hull(), y.hull());
        if !hx.grown(reach).meets(&hy) {
            continue;
        }
        let (sx, sy) = (hx.size(), hy.size());
        if sx <= 0.25 * reach && sy <= 0.25 * reach {
            let close = hx.grown(0.5 * reach).meets(&hy);
            out.push(([x.span, y.span], mid(hx.low, hx.high), close));
            if out.len() > PLACES {
                return None;
            }
            continue;
        }
        if sx >= sy {
            let [low, high] = x.halves();
            stack.push((low, y.clone()));
            stack.push((high, y));
        } else {
            let [low, high] = y.halves();
            stack.push((x.clone(), low));
            stack.push((x, high));
        }
    }
    Some(out)
}

/// Two boundary edges of a face come within a touch of each other only where
/// the stretch over which they do holds a corner both end at.
fn apart(
    solid: &Solid,
    read: &Read<'_>,
    face: usize,
    judged: &mut Judged,
    dec: &mut Decider,
) -> Result<(), Refusal> {
    let mut edges: Vec<usize> = solid.faces[face]
        .loops
        .iter()
        .flatten()
        .map(|u| u.edge)
        .collect();
    edges.sort_unstable();
    edges.dedup();
    let mut held: Vec<Option<Option<Vec<Part>>>> = vec![None; edges.len()];
    for i in 0..edges.len() {
        for j in i + 1..edges.len() {
            let (a, b) = (edges[i], edges[j]);
            if !read.chords[a]
                .bounds
                .grown(JOIN)
                .meets(&read.chords[b].bounds)
            {
                continue;
            }
            let (ea, eb) = (&solid.edges[a], &solid.edges[b]);
            // Two edges in one place between the same corners are the two
            // sides of a line the body touches itself along, as the two uses
            // of a seam are.
            let same_ends = ea.ends == eb.ends || ea.ends == [eb.ends[1], eb.ends[0]];
            if same_ends && *ea.curve == *eb.curve {
                continue;
            }
            dec.charge_work(8)?;
            for k in [i, j] {
                if held[k].is_none() {
                    held[k] = Some(parts(solid, edges[k]));
                }
            }
            let (Some(Some(pa)), Some(Some(pb))) = (&held[i], &held[j]) else {
                return Err(failed(format!(
                    "an edge near {} has no form its distance from another can be bounded in",
                    place(ea.curve.point(ea.middle()))
                )));
            };
            let p = ea.curve.point(ea.middle());
            let Some(mut places) = near(pa, pb, 2.0 * JOIN) else {
                return Err(failed(format!(
                    "two boundaries of a face run along each other near {}",
                    place(p)
                )));
            };
            dec.charge_work(1 + places.len() as u64 / 64)?;
            judged.pairs += 1;
            if places.is_empty() {
                continue;
            }
            // The ends of each edge that are at a corner of the other too:
            // one corner, or two that a file has in one place.
            let (na, nb) = (pa.len() as f64, pb.len() as f64);
            let one = |v: usize, w: usize| {
                let (v, w) = (&solid.vertices[v], &solid.vertices[w]);
                dist(v.p, w.p) <= v.tol + w.tol + JOIN
            };
            let shared = |([x, y], ..): &([[f64; 2]; 2], V, bool)| {
                let at_a = [x[0] <= 0.0, x[1] >= na];
                let at_b = [y[0] <= 0.0, y[1] >= nb];
                (0..2).any(|s| (0..2).any(|t| at_a[s] && at_b[t] && one(ea.ends[s], eb.ends[t])))
            };
            // One meeting is one unbroken stretch of the first edge. It holds a
            // corner of both where it reaches an end of that edge at a corner
            // the other ends at too, or lies within the tolerance of such a
            // corner: a loose corner stands off the ends of its edges.
            places.sort_by(|x, y| x.0[0][0].total_cmp(&y.0[0][0]));
            let within = |p: V| {
                (0..2).any(|s| {
                    (0..2).any(|t| {
                        let v = &solid.vertices[ea.ends[s]];
                        one(ea.ends[s], eb.ends[t]) && dist(v.p, p) <= v.tol + JOIN
                    })
                })
            };
            let mut bad: Option<usize> = None;
            let mut m = 0;
            while m < places.len() {
                // The stretch that starts here: every place that follows on.
                let mut end = places[m].0[0][1];
                let mut good = shared(&places[m]) || within(places[m].1);
                // The place of the stretch where the two are nearest told.
                let mut close = places[m].2.then_some(m);
                let mut n = m + 1;
                while n < places.len() && places[n].0[0][0] <= end {
                    end = end.max(places[n].0[0][1]);
                    good |= shared(&places[n]) || within(places[n].1);
                    close = close.or(places[n].2.then_some(n));
                    n += 1;
                }
                if let (false, Some(at)) = (good, close) {
                    bad = Some(at);
                    break;
                }
                m = n;
            }
            if let Some(m) = bad {
                return Err(failed(format!(
                    "two boundaries of a face touch near {} where they share no corner",
                    place(places[m].1)
                )));
            }
        }
    }
    Ok(())
}

/// Directions that are square to nothing in particular.
const WAYS: [V; 12] = [
    [0.4161, 0.6893, 0.5931],
    [-0.7071, 0.2113, 0.6748],
    [0.2308, -0.8617, 0.4518],
    [0.8433, 0.3167, -0.4345],
    [-0.3419, -0.5411, -0.7684],
    [0.5774, -0.4082, -0.7071],
    [-0.8911, -0.3742, 0.2569],
    [0.1039, 0.3615, -0.9266],
    [0.6644, 0.7209, -0.1973],
    [-0.5177, 0.8237, -0.2311],
    [0.9372, -0.1544, 0.3128],
    [-0.1647, -0.2933, 0.9417],
];

/// How far along its line a pass may be off.
fn slack(read: &Read<'_>, pass: &Pass) -> f64 {
    let face = &read.solid.faces[pass.face];
    let loose = face
        .loops
        .iter()
        .flatten()
        .map(|u| read.solid.edges[u.edge].tol)
        .fold(face.tol, f64::max);
    (4.0 * JOIN + 2.0 * loose) / pass.lean.abs().max(1e-9)
}

/// Whether the body read back is what the operation gives along one line.
/// "None" where the line tells nothing: it grazes a face of one of the bodies
/// or comes within an edge's tolerance of the edge.
fn along_line(
    inputs: [&Read<'_>; 2],
    kind: Kind,
    result: Option<&Read<'_>>,
    o: V,
    way: V,
    dec: &mut Decider,
) -> Result<Option<()>, Refusal> {
    let mut passes: Vec<(&Read<'_>, Vec<Pass>)> = Vec::new();
    for read in inputs.into_iter().chain(result) {
        match read.passes(o, way, f64::NEG_INFINITY, dec)? {
            Some(found) if depth(&found, f64::NEG_INFINITY) == 0 => passes.push((read, found)),
            _ => return Ok(None),
        }
    }
    // The stretches between passes that are longer than the passes may be off.
    let mut at: Vec<[f64; 2]> = passes
        .iter()
        .flat_map(|(read, found)| {
            found.iter().map(|pass| {
                let off = slack(read, pass);
                [pass.t - off, pass.t + off]
            })
        })
        .collect();
    at.sort_by(|x, y| x[0].total_cmp(&y[0]));
    let mut end = f64::INFINITY;
    let mut middles = Vec::new();
    for [low, high] in at {
        if low > end {
            middles.push(0.5 * (low + end));
            end = high;
        }
        end = if end.is_finite() { end.max(high) } else { high };
    }
    for t in middles {
        let deep = |i: usize| depth(&passes[i].1, t);
        let (in_a, in_b) = (deep(0), deep(1));
        let wanted = match kind {
            Kind::Unite => in_a > 0 || in_b > 0,
            Kind::Subtract => in_a > 0 && in_b <= 0,
            Kind::Intersect => in_a > 0 && in_b > 0,
        };
        let found = if passes.len() > 2 { deep(2) } else { 0 };
        // A reader takes every solid of a file as material, whichever way
        // its faces look. So each is one body deep along the line or none: a
        // hollow written as a solid of its own would be taken as filled.
        if let Some((read, found)) = passes.get(2) {
            let mut bodies: Vec<usize> = found
                .iter()
                .map(|pass| read.solid.faces[pass.face].body)
                .collect();
            bodies.sort_unstable();
            bodies.dedup();
            for body in bodies {
                let own: Vec<Pass> = found
                    .iter()
                    .filter(|pass| read.solid.faces[pass.face].body == body)
                    .copied()
                    .collect();
                if !(0..=1).contains(&depth(&own, t)) {
                    return Err(failed(format!(
                        "a solid of the written file is inside out or runs through itself near {}",
                        place(along(o, way, t))
                    )));
                }
            }
        }
        // Bodies of one part may run into each other, and then so may those
        // of the result. Where neither does, the result is one body deep.
        let single = (0..=1).contains(&in_a) && (0..=1).contains(&in_b);
        let right = if wanted {
            found >= 1 && (!single || found == 1)
        } else {
            found == 0
        };
        if !right {
            return Err(failed(format!(
                "the written result is not what the two bodies give near {}",
                place(along(o, way, t))
            )));
        }
    }
    Ok(Some(()))
}

/// A point of a face that a line through it reads: clear of the face's edges
/// by their tolerance.
fn clear(read: &Read<'_>, face: usize, p: V) -> bool {
    read.beside(face, p, JOIN) == Place::In
}

/// Points of the faces of two bodies where a face of the one is near a face
/// of the other: over the box the two faces share, and at a few distances
/// round the places where the two surfaces are nearest.
fn spots(bodies: [&Read<'_>; 2], dec: &mut Decider) -> Result<Vec<Vec<V>>, Refusal> {
    let mut all: Vec<Vec<V>> = Vec::new();
    let mut seen: BTreeSet<[i64; 3]> = BTreeSet::new();
    let mut take = |p: V, out: &mut Vec<V>| {
        if seen.insert(p.map(|x| (x * 1e6).round() as i64)) {
            out.push(p);
        }
    };
    for (own, other) in [(bodies[0], bodies[1]), (bodies[1], bodies[0])] {
        for face in 0..own.solid.faces.len() {
            if !own.boxes[face].grown(JOIN).meets(&other.bounds) {
                continue;
            }
            let f = &own.solid.faces[face];
            for there in 0..other.solid.faces.len() {
                if !own.boxes[face].grown(JOIN).meets(&other.boxes[there]) {
                    continue;
                }
                dec.charge_work(16)?;
                let mut out: Vec<V> = Vec::new();
                let g = &other.solid.faces[there];
                let common = own.boxes[face].overlap(&other.boxes[there]).grown(JOIN);
                let size = common.size();
                let centre = mid(common.low, common.high);
                let corners = common.corners();
                let starts = [
                    centre,
                    mid(centre, corners[0]),
                    mid(centre, corners[3]),
                    mid(centre, corners[5]),
                    mid(centre, corners[6]),
                ];
                let mut nearest: Vec<V> = Vec::new();
                for q in starts {
                    let foot = f.surface.foot(q, None);
                    if foot.border {
                        continue;
                    }
                    let p = f.surface.point(foot.uv);
                    if common.grown(0.5 * size).holds(p) && clear(own, face, p) {
                        take(p, &mut out);
                    }
                    // From this face to the other and back, until the point
                    // is where the two are nearest.
                    let mut c = p;
                    for _ in 0..8 {
                        let over = g.surface.point(g.surface.foot(c, None).uv);
                        c = f.surface.point(f.surface.foot(over, None).uv);
                    }
                    if common.grown(0.5 * size).holds(c)
                        && nearest.iter().all(|found| dist(*found, c) > 1e-3)
                    {
                        nearest.push(c);
                    }
                }
                for c in nearest {
                    let Some(n) = unit(f.surface.foot(c, None).normal) else {
                        continue;
                    };
                    let x = super::geom::square_to(n);
                    let y = cross(n, x);
                    for (k, r) in [3e-4, 1e-2, 0.25].into_iter().enumerate() {
                        for quarter in 0..4 {
                            let angle = 0.3
                                + 0.9 * k as f64
                                + std::f64::consts::FRAC_PI_2 * f64::from(quarter);
                            let (sine, cosine) = libm::sincos(angle);
                            let q = add(c, add(mul(x, r * cosine), mul(y, r * sine)));
                            let foot = f.surface.foot(q, None);
                            let p = f.surface.point(foot.uv);
                            if !foot.border && clear(own, face, p) {
                                take(p, &mut out);
                            }
                        }
                    }
                }
                if !out.is_empty() {
                    all.push(out);
                }
            }
        }
    }
    Ok(all)
}

/// Lines through the box the two bodies share, in any direction.
fn through(bodies: [&Read<'_>; 2], count: usize) -> Vec<[V; 2]> {
    let common = bodies[0].bounds.overlap(&bodies[1].bounds).grown(JOIN);
    let mut state = 0x9e37_79b9_7f4a_7c15u64;
    let mut next = move |low: f64, high: f64| {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        low + (high - low) * (state >> 11) as f64 / (1u64 << 53) as f64
    };
    (0..count)
        .map(|_| {
            let at: V = std::array::from_fn(|i| next(common.low[i], common.high[i]));
            let way: V = std::array::from_fn(|_| next(-1.0, 1.0));
            [at, way]
        })
        .collect()
}

/// Checks the body read back along lines placed from the two inputs.
pub(super) fn membership(
    inputs: [&Read<'_>; 2],
    kind: Kind,
    result: Option<&Read<'_>>,
    judged: &mut Judged,
    dec: &mut Decider,
) -> Result<(), Refusal> {
    if !inputs[0].bounds.grown(JOIN).meets(&inputs[1].bounds) {
        // Bodies apart: one line through each is all there is to ask.
        return Ok(());
    }
    // Where a face of the one body is near a face of the other, some line
    // must tell. A point may be on an edge of the result, where none does, so
    // the points of one pair of faces speak together.
    for near in spots(inputs, dec)? {
        let mut told = 0;
        for p in &near {
            dec.charge_work(4)?;
            judged.spots += 1;
            for way in WAYS {
                let Some(way) = unit(way) else { continue };
                if along_line(inputs, kind, result, *p, way, dec)?.is_some() {
                    told += 1;
                    judged.lines += 1;
                    break;
                }
            }
        }
        if told == 0 {
            return Err(failed(format!(
                "no line tells whether the written result is right near {}",
                place(near[0])
            )));
        }
    }
    for [p, way] in through(inputs, 48) {
        dec.charge_work(4)?;
        let Some(way) = unit(way) else { continue };
        if along_line(inputs, kind, result, p, way, dec)?.is_some() {
            judged.lines += 1;
        }
    }
    Ok(())
}
