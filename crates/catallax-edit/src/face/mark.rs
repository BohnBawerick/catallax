//! Marks a body with curves that lie on its faces (RECIPE.md section 4.23): each
//! stretch of a curve on one face stands a thin ruled sheet square to that face,
//! and the faces are cut where the sheets cross them.

use std::collections::BTreeSet;
use std::sync::Arc;

use crate::close::{FIT_STRAY, LINE_ACROSS, MARK_ACROSS, MARK_ON};
use catallax_numbers::{Decider, Refusal};

use crate::face::unroll::fitted;
use crate::geom::{Curve, Patch, Spline, Surface, V, add, dist, mul, norm, sub, unit};
use crate::meet::meeting::{along, crossing};
use crate::solid::{Edge, Face, Place, Read, Solid, Use, Vertex, refuse};

/// The sheet that stands on a solid along the curves of a wire that lies on it, and
/// the faces of the solid that it marks.
pub fn marks(
    read: &Read<'_>,
    mut pieces: Vec<(Curve, [f64; 2])>,
    dec: &mut Decider,
) -> Result<(Solid, BTreeSet<usize>), Refusal> {
    let solid = read.solid;
    // The nearest of the faces that the point is on.
    let on = |p: V| {
        let near = (0..solid.faces().len()).filter_map(|f| {
            let off = solid.faces()[f].surface.foot(p, None).signed.abs();
            (off <= MARK_ON && read.beside(f, p, MARK_ON) != Place::Out).then_some((f, off))
        });
        near.min_by(|a, b| a.1.total_cmp(&b.1)).map(|(f, _)| f)
    };
    let mut sheet = Solid::default();
    let mut touched = BTreeSet::new();
    // Where the path turns from one face onto another, as typed it is a little
    // inside one of them and short of the edge between them. It turns on the edge.
    let faces: Vec<Option<usize>> = pieces
        .iter()
        .map(|(curve, [from, to])| on(curve.point(0.5 * (from + to))))
        .collect();
    let mut turns = Vec::new();
    for (i, (curve, range)) in pieces.iter().enumerate() {
        for (end, t) in range.iter().enumerate() {
            let p = curve.point(*t);
            let other = pieces.iter().enumerate().find_map(|(j, (curve, range))| {
                let meets = j != i && range.iter().any(|t| dist(curve.point(*t), p) <= 1e-6);
                meets.then_some(faces[j])
            });
            let (Some(f), Some(Some(g))) = (faces[i], other) else {
                continue;
            };
            if f == g {
                continue;
            }
            dec.charge_work(8)?;
            let of = |face: usize| solid.faces()[face].loops.iter().flatten();
            let shared = of(f).filter(|x| of(g).any(|y| y.edge == x.edge));
            let near = shared.map(|x| (x.edge, read.nearest_on(x.edge, p)));
            let near = near.filter(|(_, near)| near.gap <= MARK_ON);
            if let Some((edge, near)) = near.min_by(|a, b| a.1.gap.total_cmp(&b.1.gap)) {
                turns.push((i, end, solid.edges()[edge].curve.point(near.t)));
            }
        }
    }
    for (i, end, q) in turns {
        let (curve, range) = &mut pieces[i];
        match curve {
            Curve::Line { .. } => {
                let mut at = range.map(|t| curve.point(t));
                at[end] = q;
                if let Some(way) = unit(sub(at[1], at[0])) {
                    *curve = Curve::Line { o: at[0], d: way };
                    *range = [0.0, dist(at[0], at[1])];
                }
            }
            Curve::Spline(s) if s.weights.is_none() => {
                let last = s.controls.len() - 1;
                s.controls[if end == 0 { 0 } else { last }] = q;
                s.kept = Default::default();
            }
            _ => {}
        }
    }
    let ends: Vec<V> = pieces
        .iter()
        .flat_map(|(curve, range)| range.map(|t| curve.point(t)))
        .collect();
    // Whether the path stops at a point, rather than going on from it.
    let stops = |p: V| ends.iter().filter(|end| dist(**end, p) <= 1e-6).count() < 2;
    for (curve, [from, to]) in pieces {
        const SAMPLES: u32 = 96;
        let at = |k: f64| from + (to - from) * k / f64::from(SAMPLES);
        let face = |t: f64| on(curve.point(t));
        // The stretches on one face each. What of the curve lies on no face is
        // left out.
        let mut runs: Vec<(usize, f64, f64)> = Vec::new();
        let mut here = face(at(0.5));
        let mut start = at(0.0);
        // A stretch that ends where the curve leaves its face goes a little
        // past, so that its cut reaches the face's border.
        let past = |t: f64| 0.01 / norm(curve.at(t).1).max(1e-12);
        let mut entered = false;
        for i in 1..=SAMPLES {
            dec.charge_work(8)?;
            let next = (i < SAMPLES).then(|| face(at(f64::from(i) + 0.5)));
            if next == Some(here) {
                continue;
            }
            let mut end = at(f64::from(i));
            if next.is_some() {
                let (mut low, mut high) = (at(f64::from(i) - 0.5), at(f64::from(i) + 0.5));
                for _ in 0..60 {
                    let middle = 0.5 * (low + high);
                    if face(middle) == here {
                        low = middle;
                    } else {
                        high = middle;
                    }
                }
                end = high;
            }
            if let Some(f) = here {
                // A path that stops beside the face's border crosses it: as
                // typed, its end is a little short of the border or past it.
                // How far, in parameters of the curve, it goes on to cross it.
                let short = |t: f64| {
                    let p = curve.point(t);
                    if !stops(p) {
                        return None;
                    }
                    let near = matches!(read.beside(f, p, MARK_ON), Place::On(_));
                    let reach = if near {
                        Some(MARK_ON)
                    } else {
                        reaches(read, f, &curve, t)
                    };
                    // Past the border by as much as a stretch that leaves its face.
                    reach.map(|reach| past(t) * ((reach + 0.01) / 0.01))
                };
                let a = match (entered, short(start)) {
                    (true, _) => start - past(start),
                    (false, Some(on)) => start - on,
                    (false, None) => start,
                };
                let b = match (next, short(end)) {
                    (Some(_), _) => end + past(end),
                    (None, Some(on)) => end + on,
                    (None, None) => end,
                };
                runs.push((f, a, b));
            }
            if let Some(next) = next {
                (here, start, entered) = (next, end, true);
            }
        }
        if runs.is_empty() {
            let p = curve.point(at(0.5 * f64::from(SAMPLES)));
            return Err(refuse(
                "boolean.imprint-off-body",
                format!(
                    "a curve of the path lies on no face of the body near ({:.4}, {:.4}, {:.4})",
                    p[0], p[1], p[2]
                ),
            ));
        }
        for (f, a, b) in runs {
            touched.insert(f);
            // In thirds, so that no piece of the sheet closes on itself.
            for third in 0..3 {
                let share = |k: u32| a + (b - a) * f64::from(k) / 3.0;
                stand(
                    &mut sheet,
                    &solid.faces()[f],
                    &curve,
                    [share(third), share(third + 1)],
                    dec,
                )?;
            }
        }
    }
    if sheet.faces().is_empty() {
        return Err(refuse("imprint.no-contact", "an empty path marks nothing"));
    }
    Ok((sheet, touched))
}

/// How far along a path its end at `t` on a face is from the face's border,
/// where the end is typed onto the next face: within [`MARK_ON`] of that face's
/// surface, so that by rule T8 the path and that face are one over the length
/// their angle gives. A typed point a hundredth of a millimetre off a face that
/// slants from the path at 30 degrees is two hundredths from the border along
/// the path. `None` where no next face is that near, or the path runs along it
/// more than across it.
fn reaches(read: &Read<'_>, face: usize, curve: &Curve, t: f64) -> Option<f64> {
    let p = curve.point(t);
    let solid = read.solid;
    let mut most: Option<f64> = None;
    for u in solid.faces()[face].loops.iter().flatten() {
        for (next, _) in &read.users[u.edge] {
            if *next == face {
                continue;
            }
            let surface = &solid.faces()[*next].surface;
            if surface.foot(p, None).signed.abs() > MARK_ON {
                continue;
            }
            let Some([sine, bend]) = crossing(curve, t, surface) else {
                continue;
            };
            let reach = along(MARK_ON, sine, bend);
            if sine >= LINE_ACROSS && read.nearest_on(u.edge, p).gap <= reach {
                most = Some(most.map_or(reach, |most| most.max(reach)));
            }
        }
    }
    most
}

/// Adds the piece of sheet that stands on a face along a piece of a curve.
fn stand(
    sheet: &mut Solid,
    face: &Face,
    curve: &Curve,
    [a, b]: [f64; 2],
    dec: &mut Decider,
) -> Result<(), Refusal> {
    let both = |s: f64| {
        let p = curve.point(a + (b - a) * s);
        let normal = face.surface.foot(p, None).normal;
        let out = if face.same { normal } else { mul(normal, -1.0) };
        let (low, high) = (sub(p, mul(out, MARK_ACROSS)), add(p, mul(out, MARK_ACROSS)));
        [low[0], low[1], low[2], high[0], high[1], high[2]]
    };
    let fit = fitted(&both, dec)?;
    let ends = [both(0.0), both(1.0)];
    let mut vertex = |p: V| {
        let found = sheet.vertices().iter().position(|v| dist(v.p, p) < 1e-7);
        found.unwrap_or_else(|| {
            sheet.vertices_mut().push(Vertex {
                p,
                tol: 2.0 * FIT_STRAY,
            });
            sheet.vertices().len() - 1
        })
    };
    let corners = [0, 1].map(|end: usize| {
        [0, 3].map(|k| vertex([ends[end][k], ends[end][k + 1], ends[end][k + 2]]))
    });
    let mut rails = [0usize; 2];
    for (side, k) in [0usize, 3].into_iter().enumerate() {
        rails[side] = sheet.edges().len();
        sheet.edges_mut().push(Edge {
            curve: Arc::new(Curve::Spline(Spline {
                degree: 3,
                knots: fit.knots.clone(),
                controls: fit
                    .controls
                    .iter()
                    .map(|c| [c[k], c[k + 1], c[k + 2]])
                    .collect(),
                weights: None,
                kept: Default::default(),
            })),
            range: [0.0, 1.0],
            ends: [corners[0][side], corners[1][side]],
            tol: 2.0 * FIT_STRAY,
        });
    }
    // The line across at an end, which the piece before may have made.
    let mut upright = |ends: [usize; 2]| -> Result<usize, Refusal> {
        if let Some(found) = sheet.edges().iter().position(|e| e.ends == ends) {
            return Ok(found);
        }
        let [p, q] = ends.map(|v| sheet.vertices()[v].p);
        let way = unit(sub(q, p))
            .ok_or_else(|| refuse("imprint.no-contact", "the path's faces have no side"))?;
        sheet.edges_mut().push(Edge {
            curve: Arc::new(Curve::Line { o: p, d: way }),
            range: [0.0, dist(p, q)],
            ends,
            tol: 2.0 * FIT_STRAY,
        });
        Ok(sheet.edges().len() - 1)
    };
    let (first, last) = (upright(corners[0])?, upright(corners[1])?);
    let one = |edge: usize, forward: bool| Use { edge, forward };
    sheet.faces_mut().push(Face {
        surface: Arc::new(Surface::Patch(Patch {
            degree: [3, 1],
            knots: [fit.knots, vec![0.0, 0.0, 1.0, 1.0]],
            controls: fit
                .controls
                .iter()
                .map(|c| vec![[c[0], c[1], c[2]], [c[3], c[4], c[5]]])
                .collect(),
            weights: None,
            samples: Default::default(),
        })),
        same: true,
        loops: vec![vec![
            one(rails[0], true),
            one(last, true),
            one(rails[1], false),
            one(first, false),
        ]],
        points: Vec::new(),
        origins: Vec::new(),
        tol: 2.0 * FIT_STRAY,
        moved: 0.0,
        body: 0,
    });
    Ok(())
}
