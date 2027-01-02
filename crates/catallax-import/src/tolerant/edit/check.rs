//! Checks a result before it is given out.
//!
//! A closed boundary, right way out, that does not run through itself has every
//! place one body deep or none (the Jordan-Brouwer theorem). Along a line that
//! depth follows from the faces it goes through, whatever made them. And along
//! any line a Boolean of bodies is one of intervals. So lines tell a result that
//! is wrong from one that is right without a second way to build it.
//!
//! A sum of volumes does not. The volume inside a boundary is a sum over its
//! faces, and a Boolean only deals the parts of the faces out again: the sums
//! agree for a cut that was lost and for a hollow that sticks out of its body.

use std::collections::BTreeSet;

use catallax_numbers::{Decider, Refusal};

use super::boolean::{JOIN, Kind};
use super::geom::{V, along, mid};
use super::solid::{Pass, Place, Read, depth, rays, refuse};

/// How many points of a part of a face are tried before it is untold.
pub(super) const TRIES: usize = 4;

/// How far along its line a pass may be off.
fn slack(read: &Read<'_>, pass: &Pass) -> f64 {
    let faces = &read.solid.faces[pass.face];
    let loose = faces
        .loops
        .iter()
        .flatten()
        .map(|u| read.solid.edges[u.edge].tol)
        .fold(faces.tol, f64::max);
    (4.0 * JOIN + 2.0 * loose) / pass.lean.abs().max(1e-9)
}

/// The middles of the stretches between the passes of some bodies along one
/// line that are longer than the passes may be off. The judgement of the
/// written file reads its lines by this too.
pub(super) fn between(passes: &[(&Read<'_>, Vec<Pass>)]) -> Vec<f64> {
    let mut at: Vec<[f64; 2]> = passes
        .iter()
        .flat_map(|(read, passes)| {
            passes.iter().map(|pass| {
                let off = slack(read, pass);
                [pass.t - off, pass.t + off]
            })
        })
        .collect();
    at.sort_by(|a, b| a[0].total_cmp(&b[0]));
    let mut out = Vec::new();
    let mut end = f64::INFINITY;
    for [low, high] in at {
        if low > end {
            out.push(0.5 * (low + end));
            end = high;
        }
        end = if end.is_finite() { end.max(high) } else { high };
    }
    out
}

/// The points of a part of a face, which are found when they are asked for, and
/// the face where the part is all of it: the body it is of and its number there.
pub(super) type Mark<'a> = (Box<dyn Fn() -> Vec<V> + 'a>, Option<[usize; 2]>);

/// Some bodies with their passes along one line.
type Lines<'r, 's> = Vec<(&'r Read<'s>, Vec<Pass>)>;

/// The passes of some bodies along one line. `None` where the line says
/// nothing: it grazes a face, or slips through a joint of a body that is not
/// tight, and so goes in and never comes out.
fn line<'r, 's>(
    bodies: &[&'r Read<'s>],
    p: V,
    dir: V,
    dec: &mut Decider,
) -> Result<Option<Lines<'r, 's>>, Refusal> {
    let mut out: Vec<(&Read<'_>, Vec<Pass>)> = Vec::new();
    for read in bodies {
        // A body that is kept as it is has been read already.
        let known = out.iter().find(|(other, _)| std::ptr::eq(*other, *read));
        let passes = match known {
            Some((_, passes)) => Some(passes.clone()),
            None => read.passes(p, dir, f64::NEG_INFINITY, dec)?,
        };
        match passes {
            Some(passes) if depth(&passes, f64::NEG_INFINITY) == 0 => out.push((read, passes)),
            _ => return Ok(None),
        }
    }
    Ok(Some(out))
}

fn untold(p: V) -> Refusal {
    refuse(
        "tolerant.check",
        format!(
            "no line tells whether the result is right near ({:.4}, {:.4}, {:.4})",
            p[0], p[1], p[2]
        ),
    )
}

/// Checks what a Boolean of two bodies gave along a line through each part of
/// their faces: `result` are the bodies that are kept, none for nothing. A face
/// that nothing cuts is kept or dropped as one, so one line through it is
/// enough, wherever the line meets it.
pub(super) fn agrees(
    [a, b]: [&Read<'_>; 2],
    kind: Kind,
    result: &[&Read<'_>],
    parts: &[Mark<'_>],
    dec: &mut Decider,
) -> Result<(), Refusal> {
    let bodies: Vec<&Read<'_>> = [a, b].into_iter().chain(result.iter().copied()).collect();
    // What one line through a point says: the faces of the two bodies it
    // went through, or nothing where it grazes one.
    let told = |p: V, dir: V, dec: &mut Decider| -> Result<Option<Vec<[usize; 2]>>, Refusal> {
        let Some(lines) = line(&bodies, p, dir, dec)? else {
            return Ok(None);
        };
        for t in between(&lines) {
            let deep = |i: usize| depth(&lines[i].1, t);
            let (in_a, in_b) = (deep(0) > 0, deep(1) > 0);
            let wanted = match kind {
                Kind::Unite => in_a || in_b,
                Kind::Subtract => in_a && !in_b,
                Kind::Intersect => in_a && in_b,
            };
            let found: i32 = (2..lines.len()).map(deep).sum();
            if found != i32::from(wanted) {
                let q = along(p, dir, t);
                return Err(refuse(
                    "tolerant.check",
                    format!(
                        "the result is not what the two bodies give near ({:.4}, {:.4}, {:.4})",
                        q[0], q[1], q[2]
                    ),
                ));
            }
        }
        let faces = lines[..2].iter().enumerate();
        Ok(Some(
            faces
                .flat_map(|(body, (_, passes))| passes.iter().map(move |pass| [body, pass.face]))
                .collect(),
        ))
    };
    // Lines where the bodies are, whatever was found there: through the
    // point of each face that is nearest the middle of a face of the other
    // body it may meet. A cut that the search for shared curves missed is
    // where two such faces are nearest.
    for p in spots([a, b]) {
        dec.charge_work(4)?;
        for dir in rays() {
            if told(p, dir, dec)?.is_some() {
                break;
            }
        }
    }
    let mut met: BTreeSet<[usize; 2]> = BTreeSet::new();
    let mut missed: Vec<(V, Option<[usize; 2]>)> = Vec::new();
    'parts: for (points, whole) in parts {
        if whole.is_some_and(|face| met.contains(&face)) {
            continue;
        }
        dec.charge_work(4)?;
        let points = points();
        if points.is_empty() {
            return Err(refuse(
                "tolerant.check",
                "a part of a face has no point to put a line through, so the result is not checked",
            ));
        }
        for (p, dir) in points
            .iter()
            .take(TRIES)
            .flat_map(|p| rays().map(move |dir| (p, dir)))
        {
            let Some(faces) = told(*p, dir, dec)? else {
                continue;
            };
            met.extend(faces);
            continue 'parts;
        }
        missed.extend(points.first().map(|p| (*p, *whole)));
    }
    // A later line may have told of a whole face.
    let left = missed
        .into_iter()
        .find(|(_, whole)| whole.is_none_or(|face| !met.contains(&face)));
    left.map_or(Ok(()), |(p, _)| Err(untold(p)))
}

/// The point of each face of two bodies that is nearest the middle of each
/// face of the other body whose box meets its own, where it is in its face.
fn spots([a, b]: [&Read<'_>; 2]) -> Vec<V> {
    let mut out = Vec::new();
    for (own, other) in [(a, b), (b, a)] {
        let near = other.bounds.grown(JOIN);
        for (face, f) in own.solid.faces.iter().enumerate() {
            if !own.boxes[face].meets(&near) {
                continue;
            }
            for there in &other.boxes {
                catallax_numbers::tick();
                if !own.boxes[face].grown(JOIN).meets(there) {
                    continue;
                }
                let foot = f.surface.foot(mid(there.low, there.high), None);
                let p = f.surface.point(foot.uv);
                if !foot.border && near.holds(p) && own.place(face, p, JOIN) == Place::In {
                    out.push(p);
                }
            }
        }
    }
    out
}

/// Checks along a line through each of some faces that no part of a body runs
/// through another.
pub(super) fn sound(
    read: &Read<'_>,
    faces: impl Iterator<Item = usize>,
    dec: &mut Decider,
) -> Result<(), Refusal> {
    'faces: for face in faces {
        dec.charge_work(4)?;
        let points = read.points_in(face);
        for (p, dir) in points
            .iter()
            .take(TRIES)
            .flat_map(|p| rays().map(move |dir| (p, dir)))
        {
            let Some(line) = line(&[read], *p, dir, dec)? else {
                continue;
            };
            for t in between(&line) {
                catallax_numbers::tick();
                if !(0..=1).contains(&depth(&line[0].1, t)) {
                    let q = along(*p, dir, t);
                    return Err(refuse(
                        "tolerant.check",
                        format!(
                            "one part of the body runs through another near ({:.4}, {:.4}, {:.4})",
                            q[0], q[1], q[2]
                        ),
                    ));
                }
            }
            continue 'faces;
        }
        return Err(match points.first() {
            Some(p) => untold(*p),
            None => refuse(
                "tolerant.check",
                "a face has no point to put a line through, so the body is not checked",
            ),
        });
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::tolerant::edit::boolean::boolean;
    use crate::tolerant::edit::drill::{DrillBand, solid};
    use crate::tolerant::edit::solid::Solid;

    fn rod(radius: f64, from: f64, to: f64) -> Solid {
        let band = DrillBand {
            depth: [0.0, to - from],
            radius: [radius; 2],
            wall: Vec::new(),
            end: Vec::new(),
        };
        solid([0.0, 0.0, from], [0.0, 0.0, 1.0], &[band]).unwrap()
    }

    /// A through bore of some radius at a place.
    fn bore(x: f64, y: f64, radius: f64) -> Solid {
        let band = DrillBand {
            depth: [0.0, 30.0],
            radius: [radius; 2],
            wall: Vec::new(),
            end: Vec::new(),
        };
        solid([x, y, -10.0], [0.0, 0.0, 1.0], &[band]).unwrap()
    }

    /// The first place where two edges of one face come together with no
    /// corner of both there: a boundary that passes one point twice, or two
    /// boundaries that touch.
    fn pinched(solid: &Solid) -> Option<String> {
        let read = Read::new(solid, &mut Decider::default()).unwrap();
        for (i, face) in solid.faces.iter().enumerate() {
            let uses: Vec<usize> = face.loops.iter().flatten().map(|u| u.edge).collect();
            for (k, &a) in uses.iter().enumerate() {
                for &b in uses[k + 1..].iter().filter(|b| **b != a) {
                    let (e, other) = (&solid.edges[a], &solid.edges[b]);
                    // The two sides of a face that is cut open along a line.
                    let range = (0..2).all(|k| e.range[k].total_cmp(&other.range[k]).is_eq());
                    if e.curve == other.curve && range {
                        continue;
                    }
                    let shared = e.ends.iter().filter(|v| other.ends.contains(v));
                    let shared: Vec<V> = shared.map(|v| solid.vertices[*v].p).collect();
                    for n in 0..=2000 {
                        let t = e.range[0] + (e.range[1] - e.range[0]) * f64::from(n) / 2000.0;
                        let p = e.curve.point(t);
                        let far = shared
                            .iter()
                            .all(|q| crate::tolerant::edit::geom::dist(*q, p) > 0.2);
                        if far && read.nearest_on(b, p).gap < 1e-4 {
                            return Some(format!("face {i}: two edges meet near {p:?}"));
                        }
                    }
                }
            }
        }
        None
    }

    /// Two bores that touch along a line, and a third: the rims of the two
    /// share a corner on the top and one on the bottom, so each face has
    /// boundaries that meet only at corners.
    #[test]
    fn bores_that_touch_share_a_corner() {
        let dec = &mut Decider::default();
        let disc = rod(30.0, 0.0, 10.0);
        let mut cut = disc.clone();
        for tool in [
            bore(-3.0, 0.0, 3.0),
            bore(3.0, 0.0, 3.0),
            bore(-12.0, 5.0, 2.0),
        ] {
            cut = boolean(&cut, &tool, Kind::Subtract, dec).unwrap();
        }
        assert_eq!(pinched(&cut), None);
        // The corner is where the rims touch, to the last digits: a little
        // beside it they would meet again with no corner.
        for z in [0.0, 10.0] {
            let at = |v: &&crate::tolerant::edit::solid::Vertex| {
                crate::tolerant::edit::geom::dist(v.p, [0.0, 0.0, z]) < 1e-7
            };
            let near: Vec<f64> = cut
                .vertices
                .iter()
                .map(|v| crate::tolerant::edit::geom::dist(v.p, [0.0, 0.0, z]))
                .filter(|far| *far < 0.5)
                .collect();
            assert_eq!(cut.vertices.iter().filter(at).count(), 1, "{z}: {near:?}");
        }
        // Two that touch along the line where the wall of the first is sewn,
        // and a bore that touches the wall of the disc from inside.
        let pair = boolean(&disc, &bore(0.0, -3.0, 3.0), Kind::Subtract, dec).unwrap();
        let pair = boolean(&pair, &bore(0.0, 3.0, 3.0), Kind::Subtract, dec).unwrap();
        assert_eq!(pinched(&pair), None);
        // The wall of the first has the line as two edges now. A later cut
        // leaves it one boundary that goes along both, and no boundary of
        // those two alone.
        let later = boolean(&pair, &bore(-12.0, 5.0, 2.0), Kind::Subtract, dec).unwrap();
        for face in &later.faces {
            for row in &face.loops {
                let lines = |u: &&crate::tolerant::edit::solid::Use| {
                    matches!(
                        *later.edges[u.edge].curve,
                        crate::tolerant::edit::geom::Curve::Line { .. }
                    )
                };
                assert!(row.len() != 2 || !row.iter().all(|u| lines(&u)), "{row:?}");
            }
        }
        let rim = boolean(&disc, &bore(27.0, 0.0, 3.0), Kind::Subtract, dec).unwrap();
        assert_eq!(pinched(&rim), None);
    }

    /// A bored disc and its mirror image, whose bores touch: every boundary of
    /// the union is simple too.
    #[test]
    fn a_mirror_image_that_touches_shares_a_corner() {
        use crate::tolerant::edit::geom::Map;
        let dec = &mut Decider::default();
        let disc = rod(30.0, 0.0, 10.0);
        let bored = boolean(&disc, &bore(-3.0, 0.0, 3.0), Kind::Subtract, dec).unwrap();
        let mirror = Map {
            rows: [[-1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
            shift: [0.0; 3],
        };
        let both = boolean(&bored, &bored.placed(&mirror), Kind::Unite, dec).unwrap();
        assert_eq!(pinched(&both), None);
        // The disc and a copy moved along, whose bores touch.
        let moved = Map {
            rows: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
            shift: [6.0, 0.0, 0.0],
        };
        let row = boolean(&bored, &bored.placed(&moved), Kind::Unite, dec).unwrap();
        assert_eq!(pinched(&row), None);
        // A row whose bores touch, which leaves both open.
        let shift = Map {
            rows: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
            shift: [6.0, 0.0, 0.0],
        };
        let wide = rod(60.0, 0.0, 10.0);
        let holed = boolean(&wide, &bore(-3.0, 0.0, 3.0), Kind::Subtract, dec).unwrap();
        let again = boolean(
            &holed,
            &bore(-3.0, 0.0, 3.0).placed(&shift),
            Kind::Subtract,
            dec,
        );
        assert_eq!(pinched(&again.unwrap()), None);
    }

    /// A part of a face with no point to put a line through is not passed as
    /// checked.
    #[test]
    fn a_part_with_no_point_is_refused() {
        let dec = &mut Decider::default();
        let (post, tool) = (rod(3.0, 0.0, 10.0), rod(1.0, -5.0, 15.0));
        let bored = boolean(&post, &tool, Kind::Subtract, dec).unwrap();
        let reads = [&post, &tool, &bored].map(|s| Read::new(s, dec).unwrap());
        let [post, tool, bored] = &reads;
        let parts: Vec<Mark> = vec![(Box::new(Vec::new), None)];
        let told = agrees([post, tool], Kind::Subtract, &[bored], &parts, dec);
        assert_eq!(told.unwrap_err().code, "tolerant.check");
    }

    /// The check has a line where a small tool is, on the large wall it is in.
    #[test]
    fn the_check_has_a_line_where_the_tool_is() {
        let dec = &mut Decider::default();
        let wall = rod(50.0, 0.0, 30.0);
        let band = DrillBand {
            depth: [0.0, 1.0],
            radius: [0.25; 2],
            wall: Vec::new(),
            end: Vec::new(),
        };
        let pin = solid([49.9, 0.0, 15.0], [1.0, 0.0, 0.0], &[band]).unwrap();
        let reads = [&wall, &pin].map(|s| Read::new(s, dec).unwrap());
        let [wall, pin] = &reads;
        let near = |p: &V| crate::tolerant::edit::geom::dist(*p, [50.0, 0.0, 15.0]) < 0.25;
        assert!(spots([wall, pin]).iter().any(near));
        // The wall alone is not what the cut gives, with no part named.
        let told = agrees([wall, pin], Kind::Subtract, &[wall], &[], dec);
        assert_eq!(told.unwrap_err().code, "tolerant.check");
    }

    /// A bore through a rod, against what a Boolean gives when it loses the
    /// bore, the rest of the rod, or the bore's wall in one of two parts.
    #[test]
    fn a_result_that_lost_something_is_refused() {
        let dec = &mut Decider::default();
        let (post, bore) = (rod(3.0, 0.0, 10.0), rod(1.0, -5.0, 15.0));
        let bored = boolean(&post, &bore, Kind::Subtract, dec).unwrap();
        let short = boolean(&post, &rod(1.0, -5.0, 5.0), Kind::Subtract, dec).unwrap();
        let reads = [&post, &bore, &bored, &short].map(|s| Read::new(s, dec).unwrap());
        let [post, bore, bored, short] = &reads;
        let mut parts: Vec<Mark> = Vec::new();
        for (body, read) in [post, bore].into_iter().enumerate() {
            for face in 0..read.solid.faces.len() {
                parts.push((Box::new(move || read.points_in(face)), Some([body, face])));
            }
        }
        let mut told =
            |result: &[&Read<'_>]| agrees([post, bore], Kind::Subtract, result, &parts, dec);
        told(&[bored]).unwrap();
        for wrong in [&[post][..], &[], &[short], &[bored, bore]] {
            assert_eq!(told(wrong).unwrap_err().code, "tolerant.check");
        }
    }
}
