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
use super::geom::{V, along};
use super::solid::{Pass, Read, depth, rays, refuse};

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
/// line that are longer than the passes may be off.
fn between(passes: &[(&Read<'_>, Vec<Pass>)]) -> Vec<f64> {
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
    let mut met: BTreeSet<[usize; 2]> = BTreeSet::new();
    let mut missed: Vec<(V, Option<[usize; 2]>)> = Vec::new();
    'parts: for (points, whole) in parts {
        if whole.is_some_and(|face| met.contains(&face)) {
            continue;
        }
        dec.charge_work(4)?;
        let points = points();
        for (p, dir) in points
            .iter()
            .take(TRIES)
            .flat_map(|p| rays().map(move |dir| (p, dir)))
        {
            let Some(lines) = line(&bodies, *p, dir, dec)? else {
                continue;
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
                    let q = along(*p, dir, t);
                    return Err(refuse(
                        "tolerant.check",
                        format!(
                            "the result is not what the two bodies give near ({:.4}, {:.4}, {:.4})",
                            q[0], q[1], q[2]
                        ),
                    ));
                }
            }
            for (body, (_, passes)) in lines[..2].iter().enumerate() {
                met.extend(passes.iter().map(|pass| [body, pass.face]));
            }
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
        if let Some(p) = points.first() {
            return Err(untold(*p));
        }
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
