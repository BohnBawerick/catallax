//! Moves the seams of closed patches to where few edges cross them, and cuts edges at
//! parameters.

use std::collections::BTreeMap;
use std::sync::Arc;

use catallax_numbers::{Decider, Refusal};

use super::geom::{Curve, Surface, dist, norm};
use super::roots::bisect;
use super::solid::{Edge, Solid, Use, Vertex};
use crate::geometry_source::rules;

/// Moves the borders of closed patches off their faces. A file may let a face
/// run across them, but a path on a patch stops at its borders.
///
/// A border stands on the seam of a face that has one. Otherwise it may stand where
/// no edge crosses it: in a gap between the edges, or at a corner that edges start
/// from, where a loop goes all the way round.
/// Where every place has an edge across it, those edges are cut there. Returns the
/// edge that each new one was cut from.
pub(super) fn seams(solid: &mut Solid, dec: &mut Decider) -> Result<Vec<usize>, Refusal> {
    let mut parents = Vec::new();
    for f in 0..solid.faces().len() {
        for i in 0..2 {
            let edges = solid.edges();
            let face = &solid.faces()[f];
            let Surface::Patch(patch) = &*Arc::clone(&face.surface) else {
                break;
            };
            if !patch.closed()[i] {
                continue;
            }
            let [from, to] = patch.domain()[i];
            let turn = to - from;
            // Each edge's path in this parameter, unbroken: read four times in
            // each of its smooth pieces, so that no step is half a turn.
            let mut paths: Vec<Vec<f64>> = Vec::new();
            let uses: Vec<usize> = face.loops.iter().flatten().map(|u| u.edge).collect();
            for u in face.loops.iter().flatten() {
                let e = &edges[u.edge];
                let at = e.curve.samples(e.range);
                dec.charge_work(8 * at.len() as u64)?;
                let mut path: Vec<f64> = Vec::with_capacity(at.len());
                let mut skipped = 0;
                for t in at {
                    let p = e.curve.point(t);
                    // At a pole the angle has no value, and what is read there would
                    // take an edge along the border for one across it. It is that of
                    // the place beside it.
                    if patch.poles().iter().any(|pole| dist(*pole, p) < 1e-6) {
                        match path.last() {
                            Some(last) => path.push(*last),
                            None => skipped += 1,
                        }
                        continue;
                    }
                    let x = face.surface.foot(p, None).uv[i];
                    path.push(match path.last() {
                        Some(last) => x + ((last - x) / turn).round() * turn,
                        None => x,
                    });
                }
                let first = path.first().copied().unwrap_or(from);
                path.splice(0..0, std::iter::repeat_n(first, skipped));
                paths.push(path);
            }
            // How many edges cross a border at `cut`, and how far the nearest
            // edge stays from it.
            let slack = 1e-6 * turn;
            let ends = |path: &[f64]| {
                [
                    path.iter().copied().fold(f64::INFINITY, f64::min),
                    path.iter().copied().fold(f64::NEG_INFINITY, f64::max),
                ]
            };
            let across = |path: &[f64], cut: f64, slack: f64| {
                let [low, high] = ends(path);
                let first = cut + ((low - cut) / turn).ceil() * turn;
                (0..)
                    .map(|k| first + f64::from(k) * turn)
                    .take_while(|at| *at <= high)
                    .any(|at| at > low + slack && at < high - slack)
            };
            let read = |cut: f64| -> (usize, f64) {
                let mut crossed = 0;
                let mut clear = f64::INFINITY;
                for path in &paths {
                    crossed += usize::from(across(path, cut, slack));
                    clear = path
                        .iter()
                        .map(|x| ((x - cut) / turn - ((x - cut) / turn).round()).abs() * turn)
                        .fold(clear, f64::min);
                }
                (crossed, clear)
            };
            let into = |x: f64| from + (x - from).rem_euclid(turn);
            // A face that is cut open already has its seam at one value of this
            // parameter, as near as the file's tolerance lets it. The border goes
            // there: from anywhere else it would cut the face. Where a corner is loose,
            // an edge that ends at the seam may run past it by as much. It ends at the
            // border, or its path stops there. Only where another edge runs farther past
            // a seam that is beside the border does that go well clear of the seam, and
            // the edge is cut there.
            let near = 1e-3 * turn;
            let loose = |edge: usize| {
                let e = &edges[edge];
                let ends = e.range.into_iter().zip(e.ends);
                ends.map(|(t, v)| {
                    let p = e.curve.point(t);
                    let off = 2.0 * e.tol.max(dist(p, solid.vertices()[v].p));
                    let (_, du, dv) = face.surface.at(face.surface.foot(p, None).uv);
                    off / norm(if i == 0 { du } else { dv }).max(f64::MIN_POSITIVE)
                })
                .fold(slack, f64::max)
                .min(near)
            };
            let seam = uses.iter().zip(&paths).find_map(|(edge, path)| {
                let [low, high] = ends(path);
                let twice = uses.iter().filter(|other| *other == edge).count() == 2;
                (twice && high - low <= near).then(|| (*edge, into(0.5 * (low + high)), high - low))
            });
            let apart = |a: f64, b: f64| ((a - b) / turn - ((a - b) / turn).round()).abs() * turn;
            let mut place = None;
            if let Some((edge, at, wide)) = seam {
                // Each of the two that meet at a corner may be loose there.
                let room = |other: usize| (loose(other) + loose(edge) + wide).min(near);
                let clear = |cut: f64| {
                    (uses.iter().zip(&paths))
                        .all(|(other, path)| *other == edge || !across(path, cut, room(*other)))
                };
                let crossed = |cut: f64| {
                    (uses.iter().zip(&paths))
                        .filter(|(other, path)| **other != edge && across(path, cut, slack))
                        .count()
                };
                // A file of few digits puts the seam beside the surface's own border.
                if apart(at, from) <= near && clear(from) {
                    if crossed(from) == 0 {
                        continue;
                    }
                    place = Some((edge, from, crossed(from)));
                } else if clear(at) {
                    place = Some((edge, at, crossed(at)));
                }
            } else if read(from).0 == 0 {
                continue;
            }
            // An edge that the face has on both sides of its border holds the border there:
            // from any other, one of the two sides would be past it.
            let aside = |x: &f64| (x - from) / turn - ((x - from) / turn).round();
            let along = |k: usize| paths[k].iter().all(|x| aside(x).abs() * turn <= slack);
            let held = (0..uses.len()).any(|k| uses[..k].contains(&uses[k]) && along(k));
            let mut all: Vec<f64> = paths.iter().flatten().map(|x| into(*x)).collect();
            all.sort_by(f64::total_cmp);
            let gaps = all.windows(2).map(|w| 0.5 * (w[0] + w[1]));
            let corners = paths.iter().map(|path| into(path[0]));
            let best = gaps
                .chain(corners)
                .filter(|cut| !held && seam.is_none_or(|(_, at, _)| apart(*cut, at) > near))
                .chain(held.then_some(from))
                .map(|cut| (read(cut), cut))
                .min_by(|a, b| a.0.0.cmp(&b.0.0).then(b.0.1.total_cmp(&a.0.1)))
                .map(|((crossed, _), cut)| (crossed, cut));
            let on_seam = place.map(|(edge, ..)| edge);
            let Some((crossed, cut)) = place.map(|(_, cut, crossed)| (crossed, cut)).or(best)
            else {
                continue;
            };
            let mut cuts: BTreeMap<usize, Vec<f64>> = BTreeMap::new();
            let mut ended: Vec<(usize, usize, f64)> = Vec::new();
            if crossed > 0 {
                for (edge, path) in uses.iter().zip(&paths) {
                    if on_seam == Some(*edge) {
                        continue;
                    }
                    let e = &edges[*edge];
                    let at = e.curve.samples(e.range);
                    for k in 0..at.len() - 1 {
                        let (x, y) = (path[k], path[k + 1]);
                        let border = cut + ((x.min(y) - cut) / turn).ceil() * turn;
                        if border > x.max(y) {
                            continue;
                        }
                        dec.charge_work(64)?;
                        let mut value = |t: f64| {
                            let z = face.surface.foot(e.curve.point(t), None).uv[i];
                            Some(z + ((x - z) / turn).round() * turn - border)
                        };
                        let Some(t) = bisect(&mut value, [at[k], at[k + 1]]) else {
                            continue;
                        };
                        // An edge that ends on the border needs no cut.
                        let p = e.curve.point(t);
                        let ends = e.ends.map(|v| &solid.vertices()[v]);
                        if ends.iter().any(|v| dist(v.p, p) <= ONE_PLACE) {
                            continue;
                        }
                        // What is past the border and all within the corner is no piece
                        // of its own, and may not stay past it either: no path in the
                        // parameters of the face goes over the border. The edge ends there.
                        let within = |k: usize| {
                            let loose = ONE_PLACE + ends[k].tol.max(e.tol);
                            let rest = [t.min(e.range[k]), t.max(e.range[k])];
                            let mut rest = e.curve.samples(rest).into_iter();
                            rest.all(|t| dist(e.curve.point(t), ends[k].p) <= loose)
                        };
                        match [0, 1].into_iter().find(|k| within(*k)) {
                            Some(end) => ended.push((*edge, end, t)),
                            // The path of the edge stops at the border.
                            None if on_seam.is_some() => {}
                            None => cuts.entry(*edge).or_default().push(t),
                        }
                    }
                }
            }
            if cut > from && cut < to {
                solid.faces_mut()[f].surface = Arc::new(Surface::Patch(patch.rolled(i, cut)));
            }
            for (edge, end, t) in ended {
                end_at(&mut solid.edges_mut()[edge], end, t);
            }
            for (edge, places) in cuts {
                let before = solid.edges().len();
                split(solid, edge, places);
                parents.extend((before..solid.edges().len()).map(|_| edge));
            }
        }
    }
    Ok(parents)
}

/// How near two places are one, in millimetres.
const ONE_PLACE: f64 = 1e-6;

/// Moves one end of an edge to another parameter. One that is a whole turn of a closed
/// curve starts where it ends, so both of its ends move, and a spline is stated from there.
fn end_at(edge: &mut Edge, end: usize, t: f64) {
    let by = t - edge.range[end];
    let long = edge.range[1] - edge.range[0];
    edge.range[end] = t;
    if edge.ends[0] != edge.ends[1] {
        return;
    }
    let same = |a: f64, b: f64| dist(edge.curve.point(a), edge.curve.point(b)) <= ONE_PLACE;
    let Curve::Spline(curve) = &*edge.curve else {
        if same(t, edge.range[1 - end] + by) {
            edge.range[1 - end] += by;
        }
        return;
    };
    let [low, high] = curve.domain();
    let turn = high - low;
    if !same(low, high) || (long - turn).abs() > rules::ONE_POINT * turn {
        return;
    }
    let start = low + (t - low).rem_euclid(turn);
    // Beside a knot it is that knot, so that no piece is too short to be one.
    let knots = curve.knots.iter().copied();
    let start = knots
        .filter(|knot| (knot - start).abs() <= 1e-3 * turn)
        .find(|knot| same(*knot, start))
        .unwrap_or(start);
    let curve = curve.rolled(start);
    edge.range = curve.domain();
    edge.curve = Arc::new(Curve::Spline(curve));
}

/// Cuts an edge at some of its parameters, in every face that uses it.
pub(super) fn split(solid: &mut Solid, edge: usize, mut places: Vec<f64>) {
    places.sort_by(f64::total_cmp);
    places.dedup_by(|a, b| (*a - *b).abs() < 1e-12 * (1.0 + b.abs()));
    let whole = solid.edges()[edge].clone();
    let mut pieces = vec![edge];
    for t in places {
        let last = pieces[pieces.len() - 1];
        solid.vertices_mut().push(Vertex {
            p: whole.curve.point(t),
            tol: whole.tol,
        });
        let v = solid.vertices().len() - 1;
        let own = &mut solid.edges_mut()[last];
        let (end, far) = (own.range[1], own.ends[1]);
        own.range[1] = t;
        own.ends[1] = v;
        solid.edges_mut().push(Edge {
            curve: Arc::clone(&whole.curve),
            range: [t, end],
            ends: [v, far],
            tol: whole.tol,
        });
        pieces.push(solid.edges().len() - 1);
    }
    for row in solid.faces_mut().iter_mut().flat_map(|f| &mut f.loops) {
        *row = row
            .iter()
            .flat_map(|u| {
                let mut uses: Vec<Use> = if u.edge == edge {
                    pieces
                        .iter()
                        .map(|p| Use {
                            edge: *p,
                            forward: u.forward,
                        })
                        .collect()
                } else {
                    vec![*u]
                };
                if !u.forward {
                    uses.reverse();
                }
                uses
            })
            .collect();
    }
}
