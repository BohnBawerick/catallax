//! Rounds and bevels edges of a binary64 solid.
//!
//! Each run of chosen edges gives a sheet of strips between their contact
//! curves ([`super::sheet`]). The sheet and the body are cut along each other,
//! and the sheet takes the place of the part of the boundary that holds the
//! chosen edges ([`super::boolean::glue`]). A strip between planes, or about one
//! axis, is a plane, cylinder, cone or torus. Any other is a spline through
//! sections square to the edge.

use std::collections::BTreeSet;
use std::sync::Arc;

use catallax_numbers::{Decider, Refusal};
use catallax_recipe::{EdgeSelection, OriginPattern, StepId};

use super::apart::{Border, meeting};
use super::boolean::{Glued, glue};
use super::geom::{Curve, Surface, V, cross, dist, dot, mul, norm};
use super::sheet::{Ball, JOINT, Link, Made, Run, fan, sheet, unite};
use super::solid::{Face, Read, Solid, refuse};
use super::strip::{Side, Supports};

/// The sharpest corner that a run goes on over, in radians. OpenCASCADE carries
/// a strip on over the same.
const BEND: f64 = 0.1;

/// What replaces a chosen edge.
#[derive(Clone, Copy, Debug)]
pub enum Blend {
    /// A rolling ball's strip, by its radius.
    Round(f64),
    /// A flat between two setbacks. The first is on the face the reference
    /// names first.
    Bevel([f64; 2]),
}

impl Blend {
    pub(super) fn code(&self, round: &'static str, bevel: &'static str) -> &'static str {
        match self {
            Self::Round(_) => round,
            Self::Bevel(_) => bevel,
        }
    }
    pub(super) fn reach(&self) -> f64 {
        match self {
            Self::Round(r) => *r,
            Self::Bevel([a, b]) => a.max(*b),
        }
    }
    pub(super) fn end(&self, detail: impl Into<String>) -> Refusal {
        refuse(
            self.code("fillet.tolerant-end", "chamfer.tolerant-end"),
            detail,
        )
    }
    pub(super) fn large(&self, detail: impl Into<String>) -> Refusal {
        refuse(
            self.code("fillet.radius-too-large", "chamfer.tolerant-clearance"),
            detail,
        )
    }
}

/// An edge to blend, with the face that takes the first setback.
type Chosen = (usize, usize);

/// Each edge's two uses: the face and the direction there.
fn users(solid: &Solid) -> Vec<Vec<(usize, bool)>> {
    let mut out = vec![Vec::new(); solid.edges.len()];
    for (i, face) in solid.faces.iter().enumerate() {
        for u in face.loops.iter().flatten() {
            out[u.edge].push((i, u.forward));
        }
    }
    out
}

fn outward(face: &Face, p: V) -> V {
    let n = face.surface.foot(p, None).normal;
    if face.same { n } else { mul(n, -1.0) }
}

/// Whether the two faces of an edge go on into each other without a crease.
fn smooth(solid: &Solid, faces: [usize; 2], edge: usize) -> bool {
    let e = &solid.edges[edge];
    e.curve.samples(e.range).into_iter().all(|t| {
        let p = e.curve.point(t);
        let [a, b] = faces.map(|f| outward(&solid.faces[f], p));
        dot(a, b) > 0.0 && norm(cross(a, b)) < 2e-3
    })
}

/// The edges a selection names.
fn select(
    solid: &Solid,
    selection: &EdgeSelection,
    blend: &Blend,
    ordered: bool,
) -> Result<Vec<Chosen>, Refusal> {
    let users = users(solid);
    let matches = |face: usize, pattern: &OriginPattern| {
        solid.faces[face].origins.iter().any(|o| pattern.matches(o))
    };
    let mut chosen: Vec<Chosen> = Vec::new();
    let real: Vec<(usize, [usize; 2])> = users
        .iter()
        .enumerate()
        .filter_map(|(i, u)| match u[..] {
            [(a, _), (b, _)] if a != b => Some((i, [a, b])),
            _ => None,
        })
        .collect();
    match selection {
        EdgeSelection::All => {
            for (edge, faces) in real {
                if !smooth(solid, faces, edge) {
                    chosen.push((edge, faces[0]));
                }
            }
        }
        EdgeSelection::Refs(references) => {
            for reference in references {
                let mut found = Vec::new();
                for (edge, [a, b]) in &real {
                    let [p, q] = &reference.between;
                    let forward = matches(*a, p) && matches(*b, q);
                    let backward = matches(*b, p) && matches(*a, q);
                    if !forward && !backward {
                        continue;
                    }
                    let ends = solid.edges[*edge].ends;
                    let touches = reference.touching.iter().all(|pattern| {
                        solid.faces.iter().enumerate().any(|(i, face)| {
                            matches(i, pattern)
                                && face.loops.iter().flatten().any(|u| {
                                    u.edge != *edge
                                        && solid.edges[u.edge].ends.iter().any(|v| ends.contains(v))
                                })
                        })
                    });
                    if touches {
                        found.push((*edge, if forward { *a } else { *b }, forward && backward));
                    }
                }
                if found.is_empty() {
                    return Err(refuse(
                        blend.code("fillet.lost-edge", "chamfer.lost-edge"),
                        format!("no edge matches {reference:?}"),
                    ));
                }
                if let Some(near) = &reference.near
                    && found.len() > 1
                {
                    let p = near.0.each_ref().map(|x| x.value().to_f64_nearest());
                    let gap = |edge: usize| {
                        let e = &solid.edges[edge];
                        let chords = super::solid::Chords::of(e, 1e-3);
                        dist(chords.near_point(e, p), p)
                    };
                    found.sort_by(|a, b| gap(a.0).total_cmp(&gap(b.0)));
                    if gap(found[1].0) - gap(found[0].0) < 1e-9 {
                        return Err(refuse(
                            "recipe.ambiguous-reference",
                            "the near point is as near to two edges",
                        ));
                    }
                    found.truncate(1);
                }
                for (edge, first, both) in found {
                    if both && ordered {
                        return Err(refuse(
                            "chamfer.ambiguous-order",
                            "an edge matches its two-distance reference both ways",
                        ));
                    }
                    if !chosen.iter().any(|(e, _)| *e == edge) {
                        chosen.push((edge, first));
                    }
                }
            }
        }
    }
    if chosen.is_empty() {
        return Err(refuse(
            blend.code("fillet.tolerant-selection", "chamfer.tolerant-selection"),
            "the selection contains no edge",
        ));
    }
    Ok(chosen)
}

/// Adds the sharp edges that go on from a chosen one without a corner of more
/// than [`BEND`].
fn run_on(solid: &Solid, chosen: &mut Vec<Chosen>) {
    let users = users(solid);
    let mut at: Vec<Vec<usize>> = vec![Vec::new(); solid.vertices.len()];
    for (i, e) in solid.edges.iter().enumerate() {
        if users[i].len() == 2 {
            at[e.ends[0]].push(i);
            if e.ends[1] != e.ends[0] {
                at[e.ends[1]].push(i);
            }
        }
    }
    let leaving = |edge: usize, v: usize| {
        let e = &solid.edges[edge];
        let k = usize::from(e.ends[0] != v);
        let t = e.curve.tangent(e.range[k]);
        t.map(|t| if k == 0 { t } else { mul(t, -1.0) })
    };
    let mut i = 0;
    while i < chosen.len() {
        let (edge, first) = chosen[i];
        i += 1;
        let ends = solid.edges[edge].ends;
        if ends[0] == ends[1] {
            continue;
        }
        let own = [users[edge][0].0, users[edge][1].0];
        for v in ends {
            let Some(out) = leaving(edge, v) else {
                continue;
            };
            for &next in &at[v] {
                if chosen.iter().any(|(e, _)| *e == next) {
                    continue;
                }
                let [(a, _), (b, _)] = users[next][..] else {
                    continue;
                };
                if a == b || smooth(solid, [a, b], next) {
                    continue;
                }
                let Some(on) = leaving(next, v) else { continue };
                if dot(out, on) > -libm::cos(BEND) {
                    continue;
                }
                // The face on the first setback's side goes on, or its
                // smooth neighbour does.
                let p = solid.vertices[v].p;
                let n = outward(&solid.faces[first], p);
                let facing = |f: usize| dot(outward(&solid.faces[f], p), n);
                let same = if own.contains(&a) && !own.contains(&b) {
                    if a == first { a } else { b }
                } else if own.contains(&b) && !own.contains(&a) {
                    if b == first { b } else { a }
                } else if facing(a) > facing(b) {
                    a
                } else {
                    b
                };
                chosen.push((next, same));
            }
        }
    }
}

/// A chosen edge as it is found again in a body that has changed: its curve, the
/// stretch of it, and the surface of the face that takes the first setback.
#[derive(Clone)]
struct Want {
    curve: Arc<Curve>,
    range: [f64; 2],
    first: Arc<Surface>,
}

impl Want {
    fn of(solid: &Solid, (edge, first): Chosen) -> Self {
        let e = &solid.edges[edge];
        Self {
            curve: Arc::clone(&e.curve),
            range: e.range,
            first: Arc::clone(&solid.faces[first].surface),
        }
    }
    /// The edges that are left of it.
    fn edges(&self, solid: &Solid, users: &[Vec<(usize, bool)>]) -> Vec<Chosen> {
        let mut out = Vec::new();
        for (i, e) in solid.edges.iter().enumerate() {
            if !Arc::ptr_eq(&e.curve, &self.curve)
                || !(self.range[0]..=self.range[1]).contains(&e.middle())
            {
                continue;
            }
            let [(a, _), (b, _)] = users[i][..] else {
                continue;
            };
            let second = Arc::ptr_eq(&solid.faces[b].surface, &self.first);
            out.push((i, if second { b } else { a }));
        }
        out
    }
}

/// The chosen edges as runs. Two that meet at a corner of their own go on from
/// one to the other. At a corner of more, each ends by itself.
fn runs(read: &Read<'_>, supports: &Supports<'_>, chosen: &[Chosen], blend: Blend) -> Vec<Run> {
    let solid = read.solid;
    let at = |v: usize| -> Vec<usize> {
        let here = |(e, _): &&Chosen| solid.edges[*e].ends.contains(&v);
        chosen.iter().filter(here).map(|(e, _)| *e).collect()
    };
    let sign = |edge: usize| {
        let [(a, _), (b, _)] = read.users[edge][..] else {
            return 0.0;
        };
        Side::new(supports, edge, [a, b], blend).map_or(0.0, |side| side.ball)
    };
    let last = |link: &Link| solid.edges[link.edge].ends[usize::from(link.forward)];
    // An edge as the link after one, if a run can go on to it.
    let onto = |link: &Link, next: usize| -> Option<Link> {
        let v = last(link);
        if next == link.edge || sign(next) * sign(link.edge) <= 0.0 {
            return None;
        }
        // Round the corner on each side, at most one edge lies between.
        let side = |i: usize| -> Option<usize> {
            let (edges, faces) = fan(read, link.edge, link.faces[i], v, &|_, edge| edge == next)?;
            (edges.len() < 2).then(|| faces.last().copied().unwrap_or(link.faces[i]))
        };
        let faces = [side(0)?, side(1)?];
        let own: Vec<usize> = read.users[next].iter().map(|(f, _)| *f).collect();
        if faces[0] == faces[1] || !faces.iter().all(|f| own.contains(f)) {
            return None;
        }
        // The setback of each side goes on with it.
        if let Blend::Bevel([x, y]) = blend
            && x.total_cmp(&y).is_ne()
        {
            let first = |edge: usize| chosen.iter().find(|(e, _)| *e == edge).map(|(_, f)| *f);
            if first(link.edge) != Some(link.faces[0]) || first(next) != Some(faces[0]) {
                return None;
            }
        }
        Some(Link {
            edge: next,
            faces,
            forward: solid.edges[next].ends[0] == v,
        })
    };
    // The link after one, if a run goes on.
    let after = |link: &Link| -> Option<Link> {
        let [a, b] = at(last(link))[..] else {
            return None;
        };
        onto(link, if a == link.edge { b } else { a })
    };
    let turned = |link: &Link| Link {
        forward: !link.forward,
        ..*link
    };
    let mut done: BTreeSet<usize> = BTreeSet::new();
    let mut out = Vec::new();
    for (edge, first) in chosen {
        if done.contains(edge) {
            continue;
        }
        let [(a, _), (b, _)] = read.users[*edge][..] else {
            continue;
        };
        let start = Link {
            edge: *edge,
            faces: if a == *first { [a, b] } else { [b, a] },
            forward: true,
        };
        let ends = solid.edges[*edge].ends;
        let mut links = vec![start];
        let mut closed = ends[0] == ends[1];
        if !closed {
            while let Some(next) = after(&links[links.len() - 1]) {
                if next.edge == *edge {
                    closed = true;
                    break;
                }
                if done.contains(&next.edge) || links.iter().any(|l| l.edge == next.edge) {
                    break;
                }
                links.push(next);
            }
            if !closed {
                while let Some(last) = after(&turned(&links[0])) {
                    if done.contains(&last.edge) || links.iter().any(|l| l.edge == last.edge) {
                        break;
                    }
                    links.insert(0, turned(&last));
                }
            }
        }
        // A run that comes back to a corner of more edges closes there, or its
        // last edge goes by itself: two ends of one run must not meet.
        if !closed && links.len() > 1 && last(&links[links.len() - 1]) == last(&turned(&links[0])) {
            closed = onto(&links[links.len() - 1], links[0].edge).is_some();
            if !closed {
                links.pop();
            }
        }
        done.extend(links.iter().map(|link| link.edge));
        out.push(Run { links, closed });
    }
    out
}

/// Edges that wait for others. Where one edge of a corner is hollow and the
/// others stand out, or the other way round, it goes first, and what is left of
/// the others runs on round it.
fn waiting(
    read: &Read<'_>,
    supports: &Supports<'_>,
    chosen: &[Chosen],
    blend: Blend,
) -> BTreeSet<usize> {
    let mut at: Vec<[Vec<usize>; 2]> = vec![Default::default(); read.solid.vertices.len()];
    for (edge, _) in chosen {
        let [(a, _), (b, _)] = read.users[*edge][..] else {
            continue;
        };
        let Some(side) = Side::new(supports, *edge, [a, b], blend) else {
            continue;
        };
        for v in read.solid.edges[*edge].ends {
            at[v][usize::from(side.ball > 0.0)].push(*edge);
        }
    }
    let mut out = BTreeSet::new();
    for [out_edges, hollow] in &at {
        if !out_edges.is_empty() && !hollow.is_empty() {
            let few = hollow.len() <= out_edges.len();
            out.extend(if few { out_edges } else { hollow });
        }
    }
    out
}

/// Replaces the chosen edges.
pub(crate) fn blend(
    source: &Solid,
    selection: &EdgeSelection,
    kind: Blend,
    ordered: bool,
    step: &StepId,
    dec: &mut Decider,
) -> Result<Solid, Refusal> {
    if !(kind.reach() > 0.0 && kind.reach().is_finite()) {
        return Err(refuse(
            kind.code(
                "fillet.non-positive-radius",
                "chamfer.non-positive-distance",
            ),
            "the size must be positive",
        ));
    }
    let shells = source.shells();
    let lumps = super::write::lumps(source, &shells, dec)?;
    let mut chosen = select(source, selection, &kind, ordered)?;
    run_on(source, &mut chosen);
    let wants: Vec<Want> = chosen.iter().map(|c| Want::of(source, *c)).collect();
    let mut whole = Solid::default();
    for (outer, voids) in lumps {
        let faces = std::iter::once(outer)
            .chain(voids)
            .flat_map(|shell| shells[shell].iter())
            .map(|face| source.faces[*face].clone())
            .collect();
        let mut lump = Solid {
            vertices: source.vertices.clone(),
            edges: source.edges.clone(),
            faces,
            ..Solid::default()
        };
        lump.compact();
        lump.join_edges();
        lump.compact();
        whole.append(&replace(lump, &wants, kind, step, dec)?);
    }
    whole.touches.extend(&source.touches);
    Ok(whole)
}

/// Replaces the chosen edges of one lump.
fn replace(
    mut lump: Solid,
    wants: &[Want],
    kind: Blend,
    step: &StepId,
    dec: &mut Decider,
) -> Result<Solid, Refusal> {
    let loose = lump.tolerance();
    let mut wants = wants.to_vec();
    let mut strips = false;
    let mut carried = Vec::new();
    for _ in 0..8 {
        let users = users(&lump);
        let mut chosen: Vec<Chosen> = Vec::new();
        for want in &wants {
            for found in want.edges(&lump, &users) {
                if chosen.iter().all(|(e, _)| *e != found.0) {
                    chosen.push(found);
                }
            }
        }
        if chosen.is_empty() {
            if strips {
                join_walls(&mut lump, &carried);
                check(&lump, step, &kind, dec)?;
            }
            return Ok(lump);
        }
        if strips {
            run_on(&lump, &mut chosen);
        }
        wants = chosen.iter().map(|c| Want::of(&lump, *c)).collect();
        strips = true;
        let before = lump.clone();
        let read = Read::new(&before, dec)?;
        let supports = Supports::new(&read, &kind);
        let wait = waiting(&read, &supports, &chosen, kind);
        if chosen.iter().any(|(e, _)| !wait.contains(e)) {
            chosen.retain(|(e, _)| !wait.contains(e));
        }
        let runs = runs(&read, &supports, &chosen, kind);
        let balls = balls(&read, &supports, &chosen, kind, step);
        for run in &runs {
            dec.charge_work(200 * run.links.len() as u64)?;
            let Made { sheet, walls } = sheet(&supports, run, kind, step, dec)?;
            let made = match glue(&lump, &sheet, dec)? {
                Glued::Done(solid, made) => {
                    lump = solid;
                    made
                }
                Glued::Short(p) => {
                    return Err(kind.large(format!(
                        "the strip runs into the body near ({:.4}, {:.4}, {:.4})",
                        p[0], p[1], p[2]
                    )));
                }
                Glued::Crossed(p) => {
                    return Err(kind.large(format!(
                        "the strip runs into a face beside it near ({:.4}, {:.4}, {:.4})",
                        p[0], p[1], p[2]
                    )));
                }
                Glued::Wide => {
                    return Err(kind.large("the strip is wider than both faces of its edge"));
                }
                Glued::Lost => {
                    return Err(kind.large("other strips take the whole of a chosen edge"));
                }
            };
            // A piece of a wall is part of the wall.
            let mut pieces: Vec<usize> = made
                .iter()
                .filter(|(_, face)| walls.contains(face))
                .map(|(face, _)| *face)
                .collect();
            pieces.sort_unstable();
            for piece in pieces.into_iter().rev() {
                if let Some(wall) = wall_of(&lump, piece) {
                    unite(&mut lump, piece, wall);
                }
            }
            lump.join_edges();
            lump.compact();
        }
        for ball in &balls {
            let made = ball
                .sheet(&lump, kind)
                .map(|sheet| glue(&lump, &sheet, dec));
            let Some(Glued::Done(solid, _)) = made.transpose()? else {
                return Err(kind.end("the strips at a corner do not close round their ball"));
            };
            lump = solid;
        }
        carried.extend(supports.carried());
        // Strips of one run may miss each other by a joint, and a loose part
        // stays as loose as it was. A wider gap is a mistake here.
        let widest = lump.tolerance();
        if widest > 4.0 * loose + 1.1 * JOINT {
            return Err(kind.end(format!(
                "an edge of the result leaves its face by {widest:.1e} mm"
            )));
        }
    }
    Err(kind.end("part of a chosen edge is left"))
}

/// The corners of exactly three chosen edges, where one ball ends all three
/// strips.
fn balls(
    read: &Read<'_>,
    supports: &Supports<'_>,
    chosen: &[Chosen],
    blend: Blend,
    step: &StepId,
) -> Vec<Ball> {
    let solid = read.solid;
    (0..solid.vertices.len())
        .filter_map(|v| {
            let here: Vec<(usize, [usize; 2])> = chosen
                .iter()
                .filter(|(e, _)| solid.edges[*e].ends.contains(&v))
                .filter_map(|(e, _)| match read.users[*e][..] {
                    [(a, _), (b, _)] => Some((*e, [a, b])),
                    _ => None,
                })
                .collect();
            let edges = <[_; 3]>::try_from(here).ok()?;
            Ball::at(supports, v, edges, blend, step)
        })
        .collect()
}

/// The face of the same surface that a piece shares an edge with.
fn wall_of(solid: &Solid, piece: usize) -> Option<usize> {
    let own = &solid.faces[piece];
    let edges: BTreeSet<usize> = own.loops.iter().flatten().map(|u| u.edge).collect();
    solid.faces.iter().enumerate().position(|(i, face)| {
        i != piece
            && face.same == own.same
            && Arc::ptr_eq(&face.surface, &own.surface)
            && face.loops.iter().flatten().any(|u| edges.contains(&u.edge))
    })
}

/// Joins the pieces of walls that were carried on past their borders to the
/// walls, which take the longer surface.
fn join_walls(lump: &mut Solid, carried: &[[Arc<Surface>; 2]]) {
    let find = |lump: &Solid| {
        lump.faces.iter().enumerate().find_map(|(i, piece)| {
            let [own, long] = carried
                .iter()
                .find(|[_, long]| Arc::ptr_eq(long, &piece.surface))?;
            let edges: BTreeSet<usize> = piece.loops.iter().flatten().map(|u| u.edge).collect();
            let wall = lump.faces.iter().enumerate().position(|(j, face)| {
                j != i
                    && face.same == piece.same
                    && [own, long].iter().any(|s| Arc::ptr_eq(s, &face.surface))
                    && face.loops.iter().flatten().any(|u| edges.contains(&u.edge))
            })?;
            Some((i, wall, Arc::clone(long)))
        })
    };
    let mut joined = false;
    while let Some((piece, wall, long)) = find(lump) {
        lump.faces[wall].surface = long;
        unite(lump, piece, wall);
        joined = true;
    }
    if joined {
        lump.join_edges();
        lump.compact();
    }
}

/// Checks a lump with new strips: no strip goes through another, and along
/// lines the body is one deep or none.
fn check(lump: &Solid, step: &StepId, kind: &Blend, dec: &mut Decider) -> Result<(), Refusal> {
    let read = Read::new(lump, dec)?;
    let strips: Vec<usize> = (0..lump.faces.len())
        .filter(|i| lump.faces[*i].origins.iter().any(|o| o.step == *step))
        .collect();
    let edges = |face: usize| -> BTreeSet<usize> {
        let uses = lump.faces[face].loops.iter().flatten();
        uses.flat_map(|u| lump.edges[u.edge].ends).collect()
    };
    for (k, a) in strips.iter().enumerate() {
        for b in &strips[k + 1..] {
            if !read.boxes[*a].meets(&read.boxes[*b]) || !edges(*a).is_disjoint(&edges(*b)) {
                continue;
            }
            // Over a very short edge the strips before and after it come as
            // near as their corners are loose.
            let loose = |v: &usize, w: &usize| {
                let (v, w) = (&lump.vertices[*v], &lump.vertices[*w]);
                let tol = v.tol + w.tol;
                (dist(v.p, w.p) <= tol).then_some(tol)
            };
            let own = edges(*a);
            let others = edges(*b);
            let touch = own
                .iter()
                .flat_map(|v| others.iter().filter_map(move |w| loose(v, w)))
                .reduce(f64::max);
            let border = touch.map(|give| Border { wide: JOINT, give });
            if let Some(p) = meeting([&read, &read], [*a, *b], border, dec)? {
                return Err(kind.large(format!(
                    "two strips run into each other near ({:.4}, {:.4}, {:.4})",
                    p[0], p[1], p[2]
                )));
            }
        }
    }
    let mut new: BTreeSet<usize> = strips.iter().copied().collect();
    for strip in &strips {
        for u in lump.faces[*strip].loops.iter().flatten() {
            new.extend(read.users[u.edge].iter().map(|(face, _)| *face));
        }
    }
    super::check::sound(&read, new.into_iter(), dec).map_err(|refusal| {
        if refusal.code == "tolerant.check" {
            kind.large(refusal.detail)
        } else {
            refusal
        }
    })
}
