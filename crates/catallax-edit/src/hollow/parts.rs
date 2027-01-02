//! A face that is moved in parts.
//!
//! Where a moved face turns back, comes to its axis or runs into itself, the
//! face is cut along lines of its own surface first and each part is moved by
//! itself ([`crate::hollow::turned`], [`apart_from_itself`]).

use std::sync::Arc;

use catallax_numbers::{Decider, Refusal};

use crate::cut::boolean::{Line, Parted, Stretch, Whole, parted};
use crate::geom::{Part, Patch, Surface, V};
use crate::meet::apart::itself;
use crate::solid::Read;

/// A range of a face's parameters, and the moved surface over it.
#[derive(Debug)]
pub(crate) struct Strip {
    pub range: Part,
    pub surface: Arc<Surface>,
}

/// What a face is cut into before it is moved.
#[derive(Debug)]
pub(crate) struct Strips {
    /// The lines between, and the point of the axis each is moved to where it is
    /// one.
    pub lines: Vec<(Line, Option<V>)>,
    pub strips: Vec<Strip>,
}

/// A face cut into its strips.
pub(crate) struct Division {
    pub strips: Strips,
    pub parted: Parted,
    /// Which parts stay, and the strip of each.
    pub stays: Vec<(usize, usize)>,
}

impl Division {
    /// Whether no line goes through the face.
    pub fn whole(&self) -> bool {
        let of_edge = |own: &Stretch| matches!(own.of, Whole::Edge(_));
        self.parted.stretches.iter().all(of_edge)
    }
}

/// Cuts a face along the lines between its strips, and tells which parts stay.
pub(crate) fn divided(
    read: &Read<'_>,
    face: usize,
    strips: Strips,
    dec: &mut Decider,
) -> Result<Division, Refusal> {
    let lines: Vec<Line> = strips.lines.iter().map(|(line, _)| *line).collect();
    let parted = parted(read, face, &lines, dec)?;
    let surface = &read.solid.faces()[face].surface;
    let turns = surface.periods();
    let mut stays = Vec::new();
    for (k, part) in parted.parts.iter().enumerate() {
        let Some(p) = part.inside.first() else {
            continue;
        };
        let uv = surface.foot(*p, None).uv;
        let strip = strips.strips.iter().position(|strip| {
            (0..2).all(|i| {
                let around = if turns[i].is_some() { -2..=2 } else { 0..=0 };
                around.into_iter().any(|n| {
                    let at = uv[i] + f64::from(n) * turns[i].unwrap_or(0.0);
                    at > strip.range[i][0] && at < strip.range[i][1]
                })
            })
        });
        stays.extend(strip.map(|strip| (k, strip)));
    }
    Ok(Division {
        strips,
        parted,
        stays,
    })
}

/// Places that part every pair of intervals: one inside each gap.
pub(crate) fn between(gaps: &mut [[f64; 2]]) -> Vec<f64> {
    gaps.sort_by(|a, b| a[1].total_cmp(&b[1]));
    let mut out: Vec<f64> = Vec::new();
    for [a, b] in gaps {
        if !out.iter().any(|t| *t > *a && *t < *b) {
            out.push(0.5 * (*a + *b));
        }
    }
    out.sort_by(f64::total_cmp);
    out
}

/// The strips of a moved spline that keep clear of themselves, where the whole
/// may not. `None` where it does. `least` is that of [`itself`].
pub(crate) fn apart_from_itself(
    patch: &Patch,
    closed: [bool; 2],
    least: f64,
    dec: &mut Decider,
) -> Result<Option<Strips>, Refusal> {
    let pairs = itself(patch, closed, least, dec)?;
    if pairs.is_empty() {
        return Ok(None);
    }
    let domain = patch.domain();
    // Each pair is parted along the parameter in which it is farther apart.
    let mut gaps: [Vec<[f64; 2]>; 2] = Default::default();
    for [p, q] in &pairs {
        let gap = [0, 1].map(|i| {
            let (first, last) = if p[i][0] <= q[i][0] { (p, q) } else { (q, p) };
            [first[i][1], last[i][0]]
        });
        let wide = [0, 1].map(|i| (gap[i][1] - gap[i][0]) / (domain[i][1] - domain[i][0]));
        let i = usize::from(wide[1] > wide[0]);
        if wide[i] > 0.0 {
            gaps[i].push(gap[i]);
        }
    }
    let mut lines = Vec::new();
    let mut rows: [Vec<[f64; 2]>; 2] = Default::default();
    for i in 0..2 {
        let stops = between(&mut gaps[i]);
        let [low, high] = domain[i];
        lines.extend(stops.iter().map(|at| {
            (
                Line {
                    way: 1 - i,
                    at: *at,
                },
                None,
            )
        }));
        if closed[i] && !stops.is_empty() {
            // The first and the last strip end where the surface closes.
            lines.push((
                Line {
                    way: 1 - i,
                    at: low,
                },
                None,
            ));
        }
        let mut all = vec![low];
        all.extend(stops);
        all.push(high);
        rows[i] = all.windows(2).map(|w| [w[0], w[1]]).collect();
    }
    if lines.is_empty() {
        return Ok(None);
    }
    let mut strips = Vec::new();
    for u in &rows[0] {
        for v in &rows[1] {
            // A little past a line that parts it, so that the line is inside.
            let own = [*u, *v];
            let wider = |i: usize| {
                let ([low, high], more) = (own[i], 0.02 * (own[i][1] - own[i][0]));
                [
                    (low - more).max(domain[i][0]),
                    (high + more).min(domain[i][1]),
                ]
            };
            strips.push(Strip {
                range: own,
                surface: Arc::new(Surface::Patch(
                    patch.stretch(0, wider(0)).stretch(1, wider(1)),
                )),
            });
        }
    }
    Ok(Some(Strips { lines, strips }))
}
