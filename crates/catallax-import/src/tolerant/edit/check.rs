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
use super::geom::V;
use super::solid::{Pass, Read, depth, rays, refuse};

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

/// A point of a part of a face, and the face where the part is all of it: the
/// body it is of and its number there.
pub(super) type Mark = (V, Option<[usize; 2]>);

/// Checks what a Boolean of two bodies gave along a line through each point:
/// `result` are the bodies that are kept, none for nothing. A face that nothing
/// cuts is kept or dropped as one, so one line through it is enough, wherever
/// the line meets it.
pub(super) fn agrees(
    [a, b]: [&Read<'_>; 2],
    kind: Kind,
    result: &[&Read<'_>],
    points: &[Mark],
    dec: &mut Decider,
) -> Result<(), Refusal> {
    let mut met: BTreeSet<[usize; 2]> = BTreeSet::new();
    for (p, whole) in points {
        if whole.is_some_and(|face| met.contains(&face)) {
            continue;
        }
        'rays: for dir in rays() {
            let mut lines: Vec<(&Read<'_>, Vec<Pass>)> = Vec::new();
            for read in [a, b].into_iter().chain(result.iter().copied()) {
                // A body that is kept as it is has been read already.
                let known = lines.iter().find(|(other, _)| std::ptr::eq(*other, read));
                let passes = match known {
                    Some((_, passes)) => passes.clone(),
                    None => match read.passes(*p, dir, f64::NEG_INFINITY, dec)? {
                        Some(passes) => passes,
                        None => continue 'rays,
                    },
                };
                lines.push((read, passes));
            }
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
                    return Err(refuse(
                        "tolerant.check",
                        format!(
                            "the result is not what the two bodies give near ({:.4}, {:.4}, {:.4})",
                            p[0] + t * dir[0],
                            p[1] + t * dir[1],
                            p[2] + t * dir[2]
                        ),
                    ));
                }
            }
            for (body, (_, passes)) in lines[..2].iter().enumerate() {
                met.extend(passes.iter().map(|pass| [body, pass.face]));
            }
            break;
        }
    }
    Ok(())
}

/// Checks along a line through each of some faces that no part of a body runs
/// through another.
pub(super) fn sound(
    read: &Read<'_>,
    faces: impl Iterator<Item = usize>,
    dec: &mut Decider,
) -> Result<(), Refusal> {
    for face in faces {
        dec.charge_work(4)?;
        let Some(p) = read.points_in(face).into_iter().next() else {
            continue;
        };
        for dir in rays() {
            let Some(passes) = read.passes(p, dir, f64::NEG_INFINITY, dec)? else {
                continue;
            };
            let line = [(read, passes)];
            for t in between(&line) {
                if !(0..=1).contains(&depth(&line[0].1, t)) {
                    return Err(refuse(
                        "tolerant.check",
                        format!(
                            "one part of the body runs through another near ({:.4}, {:.4}, {:.4})",
                            p[0] + t * dir[0],
                            p[1] + t * dir[1],
                            p[2] + t * dir[2]
                        ),
                    ));
                }
            }
            break;
        }
    }
    Ok(())
}
