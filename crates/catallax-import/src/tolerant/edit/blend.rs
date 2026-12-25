//! Rounds and bevels edges of a binary64 solid.
//!
//! Each run of chosen edges is replaced by a strip between its two contact
//! curves, one on each of its faces. The faces beside the run are cut back to
//! those curves, and the face at each end of the run is cut along the strip.
//! A strip between planes, or about one axis, is a plane, cylinder, cone or
//! torus. Any other is a spline through sections square to the edge.

use std::collections::BTreeSet;
use std::sync::Arc;

use catallax_numbers::{Decider, Refusal};
use catallax_recipe::{EdgeName, EdgeSelection, Origin, OriginPattern, Role, StepId};

use super::boolean::{Kind, boolean, chord_gap, meet};
use super::geom::{
    Bounds, Curve, Frame, Node, Patch, Spline, Surface, V, add, along, cross, dist, dot, mid, mul,
    norm, sub, unit,
};
use super::roots::bisect;
use super::section::{between, has_closed_form, sections};
use super::solid::{Chords, Edge, Face, Place, Read, Solid, Use, Vertex, refuse};

/// How far a fitted strip may stray from its sections, in millimetres.
const FIT: f64 = 2e-6;

/// How far two strips of one run may miss each other where they meet, in
/// millimetres: half of what an imported edge may stray. The gap is stored.
const JOINT: f64 = 5e-3;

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
    fn code(&self, round: &'static str, bevel: &'static str) -> &'static str {
        match self {
            Self::Round(_) => round,
            Self::Bevel(_) => bevel,
        }
    }
    fn reach(&self) -> f64 {
        match self {
            Self::Round(r) => *r,
            Self::Bevel([a, b]) => a.max(*b),
        }
    }
    fn end(&self, detail: impl Into<String>) -> Refusal {
        refuse(
            self.code("fillet.tolerant-end", "chamfer.tolerant-end"),
            detail,
        )
    }
    fn large(&self, detail: impl Into<String>) -> Refusal {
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

/// One edge of a run with what its strip is made from.
struct Side<'a> {
    solid: &'a Solid,
    edge: usize,
    /// The faces, the first taking the first setback.
    faces: [usize; 2],
    blend: Blend,
    /// The side of both faces the ball is on: -1 inside the material.
    ball: f64,
}

/// A section square to the edge.
#[derive(Clone, Copy, Debug)]
struct Section {
    /// Contact points on the two faces.
    q: [V; 2],
    /// The ball's centre; for a bevel, the edge's own point.
    c: V,
    /// The strip's middle.
    m: V,
}

impl Side<'_> {
    fn curve(&self) -> &Curve {
        &self.solid.edges[self.edge].curve
    }
    fn face(&self, i: usize) -> &Face {
        &self.solid.faces[self.faces[i]]
    }
    /// The signed distance from a face, outward positive, and its gradient.
    fn off(&self, i: usize, p: V) -> (f64, V) {
        let foot = self.face(i).surface.foot(p, None);
        if self.face(i).same {
            (foot.signed, foot.normal)
        } else {
            (-foot.signed, mul(foot.normal, -1.0))
        }
    }

    fn solve(rows: [V; 3], rhs: [f64; 3]) -> Option<V> {
        let det = dot(rows[0], cross(rows[1], rows[2]));
        if det.abs() < 1e-9 {
            return None;
        }
        Some(mul(
            add(
                add(
                    mul(cross(rows[1], rows[2]), rhs[0]),
                    mul(cross(rows[2], rows[0]), rhs[1]),
                ),
                mul(cross(rows[0], rows[1]), rhs[2]),
            ),
            1.0 / det,
        ))
    }

    fn section(&self, t: f64) -> Option<Section> {
        let (p, d) = self.curve().at(t);
        let w = unit(d)?;
        let n = [self.off(0, p).1, self.off(1, p).1];
        match self.blend {
            Blend::Round(r) => {
                let s = self.ball * r;
                let mut c = along(p, add(n[0], n[1]), s / (1.0 + dot(n[0], n[1])).max(0.05));
                for _ in 0..40 {
                    let (a, b) = (self.off(0, c), self.off(1, c));
                    let step = Self::solve([a.1, b.1, w], [s - a.0, s - b.0, dot(w, sub(p, c))])?;
                    c = add(c, step);
                    if norm(step) < 1e-13 * (1.0 + r) {
                        break;
                    }
                }
                let (a, b) = (self.off(0, c), self.off(1, c));
                if (a.0 - s).abs() > 1e-8 || (b.0 - s).abs() > 1e-8 {
                    return None;
                }
                let q = [along(c, a.1, -s), along(c, b.1, -s)];
                let toward = unit(sub(mid(q[0], q[1]), c))?;
                Some(Section {
                    q,
                    c,
                    m: along(c, toward, r),
                })
            }
            Blend::Bevel(distances) => {
                let mut q = [p; 2];
                for i in 0..2 {
                    let into = self.inward(i, p, w)?;
                    let mut x = along(p, into, distances[i]);
                    for _ in 0..40 {
                        let (off, m) = self.off(i, x);
                        let from = sub(x, p);
                        let size = norm(from);
                        let step = Self::solve(
                            [m, w, mul(from, 1.0 / size)],
                            [-off, -dot(w, from), distances[i] - size],
                        )?;
                        x = add(x, step);
                        if norm(step) < 1e-13 * (1.0 + distances[i]) {
                            break;
                        }
                    }
                    if self.off(i, x).0.abs() > 1e-8 {
                        return None;
                    }
                    q[i] = x;
                }
                Some(Section {
                    q,
                    c: p,
                    m: mid(q[0], q[1]),
                })
            }
        }
    }

    /// The direction from the edge into one of its faces.
    fn inward(&self, i: usize, p: V, w: V) -> Option<V> {
        let u = self
            .face(i)
            .loops
            .iter()
            .flatten()
            .find(|u| u.edge == self.edge)?;
        let n = self.off(i, p).1;
        unit(cross(n, if u.forward { w } else { mul(w, -1.0) }))
    }

    /// How far a point of the first or second face is past the contact
    /// curve, along an edge that leaves the run's end. Zero on the curve.
    fn past(&self, i: usize, p: V) -> Option<f64> {
        match self.blend {
            Blend::Round(r) => {
                let s = self.ball * r;
                let c = along(p, self.off(i, p).1, s);
                Some((self.off(1 - i, c).0 - s) * self.ball)
            }
            Blend::Bevel(distances) => {
                let curve = self.curve();
                let e = &self.solid.edges[self.edge];
                let middle = e.middle();
                let t = match curve {
                    Curve::Spline(_) => {
                        // Past a spline's end, its end tangent.
                        let t = curve.project(p, middle);
                        let (q, d) = curve.at(t);
                        t + dot(sub(p, q), d) / dot(d, d)
                    }
                    _ => curve.project(p, middle),
                };
                Some(dist(curve.point(t), p) - distances[i])
            }
        }
    }
}

/// A strip with its two contact curves, all at the edge's parameter.
struct Strip {
    surface: Arc<Surface>,
    /// Whether the strip's outward normal is the surface's own.
    same: bool,
    rails: [Arc<Curve>; 2],
}

impl Strip {
    fn of(
        side: &Side<'_>,
        range: [f64; 2],
        spare: f64,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        let lost = || {
            side.blend
                .large("the strip does not fit between the edge's two faces")
        };
        let [a, b] = range;
        let first = side.section(a).ok_or_else(lost)?;
        let middle = side.section(0.5 * (a + b)).ok_or_else(lost)?;
        let last = side.section(b).ok_or_else(lost)?;
        // One section is every section where both faces run along the edge.
        let long = side.curve().length(range);
        let even = (0..2).all(|i| side.face(i).surface.runs_along(side.curve(), long));
        let surface = match side.curve() {
            Curve::Line { d, .. } => {
                let d = unit(*d).ok_or_else(lost)?;
                if even {
                    match side.blend {
                        Blend::Round(r) => {
                            let x = unit(sub(first.m, first.c)).ok_or_else(lost)?;
                            Frame::new(first.c, d, Some(x)).map(|f| Surface::Cylinder { f, r })
                        }
                        Blend::Bevel(_) => {
                            let across = sub(first.q[1], first.q[0]);
                            Frame::new(first.q[0], cross(d, across), Some(d)).map(Surface::Plane)
                        }
                    }
                } else {
                    None
                }
            }
            Curve::Ellipse { f, .. } if side.curve().radius().is_some() => {
                let at = |p: V| {
                    let l = f.local(p);
                    [l[0].hypot(l[1]), l[2]]
                };
                // A contact point across the axis has passed its own centre.
                let across = [first, middle, last].iter().any(|s| {
                    s.q.iter().any(|q| {
                        let (l, m) = (f.local(*q), f.local(s.m));
                        l[0] * m[0] + l[1] * m[1] <= 0.0
                    })
                });
                if across {
                    return Err(lost());
                }
                if even {
                    match side.blend {
                        Blend::Round(r) => {
                            let [major, h] = at(first.c);
                            let g = Frame {
                                o: along(f.o, f.z, h),
                                ..*f
                            };
                            if major < 1e-9 {
                                Some(Surface::Sphere { f: g, r })
                            } else {
                                Some(Surface::Torus {
                                    f: g,
                                    major,
                                    minor: r,
                                })
                            }
                        }
                        Blend::Bevel(_) => {
                            let ([r, h], [s, k]) = (at(first.q[0]), at(first.q[1]));
                            let g = Frame {
                                o: along(f.o, f.z, h),
                                ..*f
                            };
                            Some(if (k - h).abs() < 1e-9 {
                                Surface::Plane(g)
                            } else if (r - s).abs() < 1e-9 {
                                Surface::Cylinder { f: g, r }
                            } else {
                                Surface::Cone {
                                    f: g,
                                    r,
                                    slope: (s - r) / (k - h),
                                }
                            })
                        }
                    }
                } else {
                    None
                }
            }
            _ => None,
        };
        let (surface, rails) = match surface {
            Some(surface) => {
                let rails = [0, 1].map(|i| {
                    let q = first.q[i];
                    Arc::new(match side.curve() {
                        Curve::Ellipse { f, .. } => {
                            let l = f.local(q);
                            Curve::circle(
                                Frame {
                                    o: along(f.o, f.z, l[2]),
                                    ..*f
                                },
                                l[0].hypot(l[1]),
                            )
                        }
                        // At the edge's own parameter.
                        other => {
                            let (p, d) = other.at(a);
                            Curve::Line {
                                o: along(add(q, sub(other.point(0.0), p)), d, 0.0),
                                d,
                            }
                        }
                    })
                });
                (surface, rails)
            }
            // The faces may end, or bend, close past the edge.
            None => fitted(side, range, spare, dec)
                .or_else(|_| fitted(side, range, 0.1 * spare, dec))
                .or_else(|_| fitted(side, range, 0.0, dec))?,
        };
        // Outward is away from the ball where the material is round it.
        let p = middle.m;
        let foot = surface.foot(p, None);
        let out = match side.blend {
            Blend::Round(_) => mul(sub(p, middle.c), -side.ball),
            Blend::Bevel(_) => {
                let e = side.curve().point(0.5 * (a + b));
                mul(sub(e, p), -side.ball)
            }
        };
        Ok(Self {
            same: dot(foot.normal, out) > 0.0,
            surface: Arc::new(surface),
            rails,
        })
    }
}

/// A strip as a spline through sections, past both ends of the edge by
/// `spare` where its faces allow it.
fn fitted(
    side: &Side<'_>,
    range: [f64; 2],
    spare: f64,
    dec: &mut Decider,
) -> Result<(Surface, [Arc<Curve>; 2]), Refusal> {
    // What one section across the edge costs beside the exact decisions.
    const SECTION: u64 = 32;
    let lost = || {
        side.blend
            .large("the strip does not fit between the edge's two faces")
    };
    let [a, b] = range;
    let span = b - a;
    let mut wide = range;
    if spare > 0.0 {
        for (k, way) in [(0, -1.0), (1, 1.0)] {
            let speed = norm(side.curve().at(range[k]).1).max(1e-12);
            let mut more = spare / speed;
            while more > 1e-6 * span {
                if side.section(range[k] + way * more).is_some() {
                    wide[k] = range[k] + way * more;
                    break;
                }
                more *= 0.5;
            }
        }
    }
    // The section as control points: contact, corner and contact, with the
    // corner's weight, as homogeneous coordinates.
    let round = matches!(side.blend, Blend::Round(_));
    let row = |t: f64| -> Option<[f64; 10]> {
        let s = side.section(t)?;
        let mut out = [0.0; 10];
        out[..3].copy_from_slice(&s.q[0]);
        out[3..6].copy_from_slice(&s.q[1]);
        if let Blend::Round(r) = side.blend {
            let toward = unit(sub(s.m, s.c))?;
            let w = dot(toward, sub(s.q[0], s.c)) / r;
            let corner = along(s.c, toward, r / w);
            for k in 0..3 {
                out[6 + k] = corner[k] * w;
            }
            out[9] = w;
        }
        Some(out)
    };
    let node = |t: f64| -> Option<Node<10>> {
        // Read on each side alone: the edge's curve may bend differently
        // before and after a knot or its own end.
        let h = 1e-5 * span;
        let m = row(t)?;
        let side = |h: f64| -> Option<[f64; 10]> {
            let (p, q) = (row(t + h)?, row(t + 2.0 * h)?);
            Some(std::array::from_fn(|k| {
                (4.0 * p[k] - 3.0 * m[k] - q[k]) / (2.0 * h)
            }))
        };
        let (before, after) = (side(-h), side(h));
        let d = [before.or(after)?, after.or(before)?];
        Some(Node { t, p: m, d })
    };
    let wide = [
        if wide[0] < a {
            wide[0] + 2e-5 * span
        } else {
            a
        },
        if wide[1] > b {
            wide[1] - 2e-5 * span
        } else {
            b
        },
    ];
    let mut stops: Vec<f64> = match side.curve() {
        Curve::Spline(s) => s.breaks(wide),
        _ => (0..=4)
            .map(|k| wide[0] + (wide[1] - wide[0]) * f64::from(k) / 4.0)
            .collect(),
    };
    for t in range {
        if stops.iter().all(|s| (s - t).abs() > 1e-9 * span) {
            stops.push(t);
        }
    }
    stops.sort_by(f64::total_cmp);
    dec.charge_work(5 * SECTION * stops.len() as u64)?;
    let mut nodes = stops
        .iter()
        .map(|t| node(*t))
        .collect::<Option<Vec<_>>>()
        .ok_or_else(lost)?;
    // A span depends on its own two nodes alone, so one that fits stays.
    let mut fits = vec![false; nodes.len()];
    for _ in 0..16 {
        let fit = Spline::hermite(&nodes);
        let mut more = Vec::with_capacity(nodes.len());
        let mut kept = Vec::with_capacity(nodes.len());
        let mut grown = false;
        for (pair, fitted) in nodes.windows(2).zip(&fits) {
            more.push(pair[0]);
            kept.push(true);
            if *fitted {
                continue;
            }
            dec.charge_work(8 * SECTION)?;
            let mut off = 0.0f64;
            for s in [0.3, 0.5, 0.7] {
                let t = pair[0].t + s * (pair[1].t - pair[0].t);
                let (have, want) = (fit.at(t).0, row(t).ok_or_else(lost)?);
                for k in 0..10 {
                    off = off.max((have[k] - want[k]).abs());
                }
            }
            if off > FIT {
                more.push(node(0.5 * (pair[0].t + pair[1].t)).ok_or_else(lost)?);
                kept.pop();
                kept.extend([false, false]);
                grown = true;
            }
        }
        more.push(nodes[nodes.len() - 1]);
        kept.push(true);
        if !grown {
            let rail = |at: usize| {
                Arc::new(Curve::Spline(Spline {
                    degree: 3,
                    knots: fit.knots.clone(),
                    controls: fit
                        .controls
                        .iter()
                        .map(|c| [c[at], c[at + 1], c[at + 2]])
                        .collect(),
                    weights: None,
                }))
            };
            let controls = fit
                .controls
                .iter()
                .map(|c| {
                    let (p, q) = ([c[0], c[1], c[2]], [c[3], c[4], c[5]]);
                    if round {
                        vec![p, [c[6] / c[9], c[7] / c[9], c[8] / c[9]], q]
                    } else {
                        vec![p, q]
                    }
                })
                .collect();
            let surface = Surface::Patch(Patch {
                degree: [3, if round { 2 } else { 1 }],
                knots: [
                    fit.knots.clone(),
                    if round {
                        vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]
                    } else {
                        vec![0.0, 0.0, 1.0, 1.0]
                    },
                ],
                controls,
                weights: round.then(|| fit.controls.iter().map(|c| vec![1.0, c[9], 1.0]).collect()),
                samples: Default::default(),
            });
            return Ok((surface, [rail(0), rail(3)]));
        }
        nodes = more;
        fits = kept;
        if nodes.len() > 600 {
            break;
        }
    }
    Err(refuse(
        side.blend
            .code("fillet.tolerant-support", "chamfer.tolerant-support"),
        "the strip could not be followed closely enough",
    ))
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
    // The lumps, and the hollows in each, as the selection leaves them.
    let shells = source.shells();
    let lumps = super::write::lumps(source, &shells, dec)?;
    let mut chosen = select(source, selection, &kind, ordered)?;
    run_on(source, &mut chosen, kind.reach());
    let mut out = source.clone();
    out.join_edges();
    // Joining may have renumbered nothing: it only drops edges.
    chosen.retain(|(e, _)| users(&out)[*e].len() == 2);
    let runs = runs(&out, &chosen, &kind)?;
    let mut fresh: BTreeSet<usize> = BTreeSet::new();
    // Where material went or came: round each run and its strips.
    let mut places: Vec<Bounds> = Vec::new();
    // The two faces beside each strip.
    let mut supports: Vec<[usize; 2]> = Vec::new();
    for run in runs {
        dec.charge_work(200 * run.len() as u64)?;
        let first = out.faces.len();
        let mut place = Bounds::EMPTY;
        for (edge, _) in &run {
            place.join(&Chords::of(&out.edges[*edge], 1e-3).bounds);
        }
        supports.extend(replace(&mut out, &run, kind, step, &mut fresh, dec)?);
        for face in &out.faces[first..] {
            for u in face.loops.iter().flatten() {
                place.join(&Chords::of(&out.edges[u.edge], 1e-3).bounds);
            }
        }
        places.push(place);
    }
    out.check_closed().map_err(|why| {
        kind.end(format!(
            "the faces round the edge do not close again: {why}"
        ))
    })?;
    let widest = out.measure(&|e| fresh.contains(&e), dec)?;
    // Strips of one run may miss each other by a joint, and a loose part stays
    // as loose as it was. A wider gap is a mistake here.
    if widest > 4.0 * source.tolerance() + 1.1 * JOINT {
        return Err(kind.end(format!(
            "an edge of the result leaves its face by {widest:.1e} mm"
        )));
    }
    let changed: BTreeSet<usize> = (0..out.faces.len())
        .filter(|i| {
            let mut uses = out.faces[*i].loops.iter().flatten();
            uses.any(|u| fresh.contains(&u.edge))
        })
        .collect();
    super::read::seams(&mut out, dec)?;
    let strips = source.faces.len()..out.faces.len();
    let mut whole = Solid::default();
    let all = out.shells();
    for (outer, voids) in lumps {
        // A shell keeps its faces, and takes the strips between them.
        let grown = |shell: usize| -> &Vec<usize> {
            let first = shells[shell][0];
            all.iter()
                .find(|faces| faces.contains(&first))
                .expect("a shell of the source")
        };
        let part = |faces: Vec<usize>| {
            let mut part = Solid {
                vertices: out.vertices.clone(),
                edges: out.edges.clone(),
                faces: faces.iter().map(|face| out.faces[*face].clone()).collect(),
                ..Solid::default()
            };
            part.compact();
            part
        };
        let is_changed = |faces: &[usize]| faces.iter().any(|face| changed.contains(face));
        // A hollow beside a strip is taken out, and cut again from what the
        // strip leaves. So a strip may break into it.
        let (near, kept): (Vec<usize>, Vec<usize>) = voids.into_iter().partition(|void| {
            let faces = grown(*void);
            let mut own = Bounds::EMPTY;
            for u in faces
                .iter()
                .flat_map(|face| out.faces[*face].loops.iter().flatten())
            {
                own.join(&Chords::of(&out.edges[u.edge], 1e-3).bounds);
            }
            // A hollow with no edges to say where it is may be anywhere.
            let there = own.low[0] > own.high[0]
                || places
                    .iter()
                    .any(|place| place.meets(&own.grown(own.size())));
            !is_changed(faces) && there
        });
        let faces: Vec<usize> = std::iter::once(outer)
            .chain(kept)
            .flat_map(|shell| grown(shell).iter().copied())
            .collect();
        let mut lump = part(faces.clone());
        if is_changed(&faces) {
            check(&lump, &faces, strips.start, &supports, &changed, &kind, dec)?;
            for void in near {
                let mut hollow = part(grown(void).clone());
                hollow.turn_over();
                lump = boolean(&lump, &hollow, Kind::Subtract, dec)?;
            }
        } else {
            lump = part(
                faces
                    .into_iter()
                    .chain(near.into_iter().flat_map(|v| grown(v).clone()))
                    .collect(),
            );
        }
        whole.append(&lump);
    }
    whole.touches.extend(&source.touches);
    Ok(whole)
}

/// Checks a lump with new strips. `faces` are the numbers its faces had when
/// `changed` and the `supports` beside each strip were told. The strips are
/// those from `first` on.
fn check(
    lump: &Solid,
    faces: &[usize],
    first: usize,
    supports: &[[usize; 2]],
    changed: &BTreeSet<usize>,
    kind: &Blend,
    dec: &mut Decider,
) -> Result<(), Refusal> {
    let read = Read::new(lump, dec)?;
    for (i, old) in faces.iter().enumerate() {
        if changed.contains(old) && !read.is_one_part(i) {
            return Err(kind.large("the strip runs off a face beside the edge"));
        }
        let Some(beside) = old.checked_sub(first).map(|strip| supports[strip]) else {
            continue;
        };
        for (other, number) in faces.iter().enumerate() {
            // A strip touches the two faces beside it all along the edges
            // between them. Any other it may only end on.
            if other == i
                || *number >= first && other < i
                || beside.contains(number)
                || !read.boxes[i].meets(&read.boxes[other])
            {
                continue;
            }
            // Two strips of one run touch all round the edge between them, and
            // no curve leaves that edge to be followed. The check along lines
            // stands alone there.
            let edges = |face: usize| lump.faces[face].loops.iter().flatten();
            let goes_on = edges(i).any(|u| {
                edges(other).any(|v| u.edge == v.edge)
                    && (*number >= first || smooth(lump, [i, other], u.edge))
            });
            if goes_on {
                continue;
            }
            let Some(near) = in_reach(&read, i, other, 2.0 * kind.reach(), dec)? else {
                continue;
            };
            if let Some(p) = super::boolean::through(&read, [i, other], &near, dec)? {
                return Err(kind.large(format!(
                    "the strip passes through another part of the body near ({:.4}, {:.4}, {:.4})",
                    p[0], p[1], p[2]
                )));
            }
        }
    }
    let new = (0..faces.len()).filter(|i| changed.contains(&faces[*i]));
    super::check::sound(&read, new, dec).map_err(|refusal| {
        if refusal.code == "tolerant.check" {
            kind.large(refusal.detail)
        } else {
            refusal
        }
    })
}

/// The part of a strip that another face may meet, in a box, if any may.
///
/// A strip is a ribbon: each of its points is no farther than its width from
/// one of its long edges. A distance from a surface changes no faster than the
/// way between two points, so where the surface is farther from the edge than
/// the width, it is clear of the strip.
fn in_reach(
    read: &Read<'_>,
    strip: usize,
    other: usize,
    wide: f64,
    dec: &mut Decider,
) -> Result<Option<Bounds>, Refusal> {
    let surface = &read.solid.faces[other].surface;
    let mut near = Bounds::EMPTY;
    let mut any = false;
    for u in read.solid.faces[strip].loops.iter().flatten() {
        let e = &read.solid.edges[u.edge];
        let mut stack = vec![e.range];
        while let Some([a, b]) = stack.pop() {
            dec.charge_work(1)?;
            let m = 0.5 * (a + b);
            let p = e.curve.point(m);
            // From here to either end is no farther than the whole stretch.
            let long = e.curve.length([a, b]);
            let reach = wide + e.tol + long;
            if !read.boxes[other].grown(reach).holds(p)
                || surface.foot(p, None).signed.abs() > reach
            {
                continue;
            }
            if long > 0.5 * wide {
                stack.extend([[a, m], [m, b]]);
                continue;
            }
            let mut place = Bounds::EMPTY;
            place.take(p);
            near.join(&place.grown(reach));
            any = true;
        }
    }
    Ok(any.then_some(near))
}

/// Adds the sharp edges that go on from a chosen one without a corner. A turn
/// of half a degree is none, where two strips of this size still meet.
fn run_on(solid: &Solid, chosen: &mut Vec<Chosen>, reach: f64) {
    let bend = (0.5 * JOINT / reach).min(0.01);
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
                if dot(out, on) > -libm::cos(bend) {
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

/// The chosen edges as chains, each in the order it is travelled.
fn runs(solid: &Solid, chosen: &[Chosen], blend: &Blend) -> Result<Vec<Vec<Chosen>>, Refusal> {
    let mut left: Vec<Chosen> = chosen.to_vec();
    let mut out = Vec::new();
    let shared = |v: usize| {
        chosen
            .iter()
            .filter(|(e, _)| solid.edges[*e].ends.contains(&v))
            .count()
    };
    for (e, _) in chosen {
        for v in solid.edges[*e].ends {
            let ends = solid.edges[*e].ends;
            if ends[0] != ends[1] && shared(v) > 2 {
                return Err(corner(blend));
            }
        }
    }
    while let Some(first) = left.pop() {
        let mut run = vec![first];
        let [mut a, mut b] = solid.edges[first.0].ends;
        if a != b {
            while let Some(k) = left
                .iter()
                .position(|(e, _)| solid.edges[*e].ends.iter().any(|v| *v == a || *v == b))
            {
                let next = left.remove(k);
                let ends = solid.edges[next.0].ends;
                if ends.contains(&b) {
                    b = if ends[0] == b { ends[1] } else { ends[0] };
                    run.push(next);
                } else {
                    a = if ends[0] == a { ends[1] } else { ends[0] };
                    run.insert(0, next);
                }
                if a == b {
                    break;
                }
            }
        }
        out.push(run);
    }
    Ok(out)
}

fn corner(blend: &Blend) -> Refusal {
    blend.end("the chosen edges meet at a corner, where each needs its own end")
}

/// One edge of a run while it is replaced.
struct Part {
    edge: usize,
    faces: [usize; 2],
    ball: f64,
    strip: Strip,
    /// The rails' parameters and vertices at the edge's two ends.
    ends: [[(f64, usize); 2]; 2],
}

/// The end of a run on one face: that face, the run's end vertex, the edges
/// beside the run there, and the pieces that lengthen those. The strip's cap
/// goes into the face between them.
type End = (usize, usize, [usize; 2], [Option<usize>; 2]);

fn replace(
    solid: &mut Solid,
    run: &[Chosen],
    kind: Blend,
    step: &StepId,
    fresh: &mut BTreeSet<usize>,
    dec: &mut Decider,
) -> Result<Vec<[usize; 2]>, Refusal> {
    let before = solid.clone();
    // An end may miss its neighbours by what the part itself does.
    let slack = 1e-5 + 2.0 * before.tolerance().min(0.01);
    let read = Read::new(&before, dec)?;
    let closed_edge = run.len() == 1 && {
        let e = &before.edges[run[0].0];
        e.ends[0] == e.ends[1]
    };
    let vertex_uses = |v: usize| {
        run.iter()
            .filter(|(e, _)| before.edges[*e].ends.contains(&v))
            .count()
    };
    let mut parts: Vec<Part> = Vec::new();
    for (edge, first) in run {
        let e = &before.edges[*edge];
        let [(a, _), (b, _)] = read.users[*edge][..] else {
            return Err(kind.end("the edge has no two faces"));
        };
        let faces = if a == *first { [a, b] } else { [b, a] };
        let probe = Side {
            solid: &before,
            edge: *edge,
            faces,
            blend: kind,
            ball: 1.0,
        };
        // Which side of the faces the ball rolls on, all along the edge.
        let sides: Vec<Option<f64>> = e
            .curve
            .samples(e.range)
            .into_iter()
            .map(|t| {
                let p = e.curve.point(t);
                let w = e.curve.tangent(t)?;
                let [x, y] =
                    [0, 1].map(|i| Some(dot(probe.inward(i, p, w)?, probe.off(1 - i, p).1)));
                let (x, y) = (x?, y?);
                ((x > 0.0) == (y > 0.0) && x.abs().min(y.abs()) > 1e-6).then(|| x.signum())
            })
            .collect();
        let ball = match sides[..] {
            [Some(ball), ..] if sides.iter().all(|side| *side == Some(ball)) => ball,
            _ => {
                return Err(refuse(
                    kind.code("fillet.tolerant-support", "chamfer.tolerant-support"),
                    "the edge's two faces run on smoothly, so there is no corner to replace",
                ));
            }
        };
        let side = Side { ball, ..probe };
        let spare = if closed_edge { 0.0 } else { 3.0 * kind.reach() };
        let strip = Strip::of(&side, e.range, spare, dec)?;
        parts.push(Part {
            edge: *edge,
            faces,
            ball,
            strip,
            ends: [[(0.0, usize::MAX); 2]; 2],
        });
    }
    let side_of = |part: &Part| Side {
        solid: &before,
        edge: part.edge,
        faces: part.faces,
        blend: kind,
        ball: part.ball,
    };
    // The edges that leave a vertex beside a run's edge, on one of its faces.
    let beside = |edge: usize, face: usize, v: usize| -> Option<usize> {
        for row in &before.faces[face].loops {
            for (k, u) in row.iter().enumerate() {
                if u.edge != edge {
                    continue;
                }
                let [from, to] = before.run(*u);
                let next = row[(k + 1) % row.len()].edge;
                let last = row[(k + row.len() - 1) % row.len()].edge;
                if from == to {
                    return (next != edge).then_some(next);
                }
                return Some(if to == v { next } else { last });
            }
        }
        None
    };
    // Cuts an edge that leaves the run at a vertex back to a contact curve.
    let mut cut: Vec<(usize, usize, f64, usize)> = Vec::new();
    let mut cut_back = |solid: &mut Solid,
                        part: &Part,
                        i: usize,
                        edge: usize,
                        v: usize|
     -> Result<usize, Refusal> {
        if let Some((.., made)) = cut.iter().find(|(e, w, ..)| *e == edge && *w == v) {
            return Ok(*made);
        }
        let side = side_of(part);
        let e = &before.edges[edge];
        let k = usize::from(e.ends[0] != v);
        let (from, to) = (e.range[k], e.range[1 - k]);
        let mut value = |t: f64| side.past(i, e.curve.point(t));
        let start = value(from + 1e-9 * (to - from));
        let mut found = None;
        let mut last = from + 1e-9 * (to - from);
        for n in 1..=64 {
            let t = from + (to - from) * f64::from(n) / 64.0;
            let (Some(a), Some(b)) = (start, value(t)) else {
                break;
            };
            if (a > 0.0) != (b > 0.0) {
                found = bisect(&mut value, [last, t]);
                break;
            }
            last = t;
        }
        let Some(t) = found else {
            let l = dist(e.curve.point(from), e.curve.point(to));
            return Err(kind.large(format!(
                "the strip runs past the whole of a neighbouring edge {l:.4} mm long"
            )));
        };
        solid.vertices.push(Vertex {
            p: e.curve.point(t),
            tol: 0.0,
        });
        let made = solid.vertices.len() - 1;
        let own = &mut solid.edges[edge];
        own.range[k] = t;
        own.ends[k] = made;
        cut.push((edge, v, t, made));
        Ok(made)
    };
    // The curves across the strip's ends: the edge, by run edge and end.
    let mut caps: Vec<[Option<usize>; 2]> = vec![[None, None]; parts.len()];
    let mut ends_done: Vec<(usize, [usize; 2], usize)> = Vec::new();
    let mut moved: Vec<usize> = Vec::new();
    let mut inserts: Vec<End> = Vec::new();
    // Pieces that lengthen a neighbouring edge: the run's edge, its end, the
    // side, and the piece.
    let mut growth: Vec<(usize, usize, usize, usize)> = Vec::new();
    for n in 0..parts.len() {
        let edge = parts[n].edge;
        let e = before.edges[edge].clone();
        for k in 0..2 {
            let v = e.ends[k];
            let t = e.range[k];
            if closed_edge && k == 1 {
                parts[n].ends[1] = parts[n].ends[0].map(|(t, v)| (t + e.range[1] - e.range[0], v));
                continue;
            }
            let section = side_of(&parts[n])
                .section(t)
                .ok_or_else(|| kind.large("the strip does not reach the end of the edge"))?;
            let neighbours: [Option<usize>; 2] = [0, 1].map(|i| beside(edge, parts[n].faces[i], v));
            let joint = !closed_edge && vertex_uses(v) == 2;
            if let Some((_, made, cap)) = ends_done.iter().find(|(w, ..)| joint && *w == v) {
                // The next edge of the run starts where the last ended.
                let (made, cap) = (*made, *cap);
                for i in 0..2 {
                    // Match the last strip's points to this one's sides.
                    let p = section.q[i];
                    let w = made
                        .into_iter()
                        .min_by(|a, b| {
                            dist(solid.vertices[*a].p, p).total_cmp(&dist(solid.vertices[*b].p, p))
                        })
                        .expect("two points");
                    if dist(solid.vertices[w].p, p) > JOINT {
                        return Err(kind.end("the edges of the run do not go on smoothly"));
                    }
                    parts[n].ends[k][i] = (t, w);
                }
                caps[n][k] = Some(cap);
                continue;
            }
            let mut made = [usize::MAX; 2];
            if joint {
                let others: Vec<usize> = run
                    .iter()
                    .map(|(e, _)| *e)
                    .filter(|e| *e != edge && before.edges[*e].ends.contains(&v))
                    .collect();
                for i in 0..2 {
                    made[i] = match neighbours[i] {
                        Some(next) if !others.contains(&next) => {
                            cut_back(solid, &parts[n], i, next, v)?
                        }
                        _ => {
                            solid.vertices.push(Vertex {
                                p: section.q[i],
                                tol: 0.0,
                            });
                            solid.vertices.len() - 1
                        }
                    };
                }
            } else if closed_edge {
                for i in 0..2 {
                    made[i] = match neighbours[i] {
                        Some(next) if read.is_seam(parts[n].faces[i], next) => {
                            cut_back(solid, &parts[n], i, next, v)?
                        }
                        Some(_) => {
                            return Err(kind.end("another edge meets the closed edge"));
                        }
                        None => {
                            solid.vertices.push(Vertex {
                                p: section.q[i],
                                tol: 0.0,
                            });
                            solid.vertices.len() - 1
                        }
                    };
                }
            } else {
                let [Some(x), Some(y)] = neighbours else {
                    return Err(kind.end("the edge stops inside a face"));
                };
                let third = |x: usize, own: usize| {
                    read.users[x].iter().map(|(f, _)| *f).find(|f| *f != own)
                };
                let (p, q) = (third(x, parts[n].faces[0]), third(y, parts[n].faces[1]));
                match (p, q) {
                    (Some(p), Some(q)) if p == q && x != y => {
                        let end = &before.faces[p].surface;
                        let mut grown = [None; 2];
                        for (i, beside) in [x, y].into_iter().enumerate() {
                            let supports =
                                [&before.faces[parts[n].faces[i]].surface, end].map(|s| &**s);
                            (made[i], grown[i]) = end_on(
                                solid,
                                &before,
                                &parts[n].strip.rails[i],
                                [e.range[k], e.range[1 - k]],
                                supports,
                                beside,
                                v,
                                slack,
                                &kind,
                                dec,
                            )?;
                            moved.push(beside);
                            if let Some(piece) = grown[i] {
                                fresh.insert(piece);
                                growth.push((n, k, i, piece));
                            }
                        }
                        inserts.push((p, v, [x, y], grown));
                    }
                    _ => {
                        return Err(kind.end(
                            "more than one face meets the end of the edge, so the strip has no single face to end on",
                        ));
                    }
                }
            }
            for i in 0..2 {
                let p = solid.vertices[made[i]].p;
                let rail = &parts[n].strip.rails[i];
                // A closed spline has the same point at both ends of its
                // parameters, and none past them.
                let at = if closed_edge && rail.period().is_none() {
                    t
                } else {
                    rail.project(p, t)
                };
                let gap = dist(rail.point(at), p);
                if gap > if joint { JOINT } else { slack } {
                    return Err(kind.end(format!(
                        "the strip misses the edge beside it by {gap:.2e} mm"
                    )));
                }
                parts[n].ends[k][i] = (at, made[i]);
            }
            // The curve across the end.
            let third = inserts
                .last()
                .filter(|(_, w, ..)| !joint && !closed_edge && *w == v);
            let across = match third {
                Some((face, ..)) => cap_on(
                    &parts[n].strip.surface,
                    &before.faces[*face].surface,
                    made.map(|m| solid.vertices[m].p),
                    section.m,
                    &kind,
                    dec,
                )?,
                None => {
                    let ends = made.map(|m| solid.vertices[m].p);
                    if closed_edge && (0..2).any(|i| dist(ends[i], section.q[i]) > 1e-6) {
                        if matches!(*parts[n].strip.surface, Surface::Patch(_)) {
                            return Err(kind.end("the seams beside the closed edge do not line up"));
                        }
                        continue;
                    }
                    square(&section, ends, &kind)
                        .ok_or_else(|| kind.end("the strip has no width"))?
                }
            };
            let (curve, range, turned) = across;
            solid.edges.push(Edge {
                curve: Arc::new(curve),
                range,
                ends: if turned { [made[1], made[0]] } else { made },
                tol: 0.0,
            });
            let cap = solid.edges.len() - 1;
            fresh.insert(cap);
            caps[n][k] = Some(cap);
            if joint {
                ends_done.push((v, made, cap));
            }
        }
    }
    fresh.extend(cut.iter().map(|(edge, ..)| *edge));
    fresh.extend(moved.iter().copied());
    // The edges the run's strips may touch: its own, and those cut back.
    let beside_run: BTreeSet<usize> = run
        .iter()
        .map(|(e, _)| *e)
        .chain(cut.iter().map(|(e, ..)| *e))
        .chain(moved.iter().copied())
        .collect();
    // The rails, and the faces beside the run.
    for (n, part) in parts.iter().enumerate() {
        let mut row_uses: Vec<Use> = Vec::new();
        for i in 0..2 {
            let [(a, v), (b, w)] = [part.ends[0][i], part.ends[1][i]];
            if b - a <= 0.0 {
                return Err(kind.large("the strip is longer at its ends than the edge"));
            }
            solid.edges.push(Edge {
                curve: Arc::clone(&part.strip.rails[i]),
                range: [a, b],
                ends: [v, w],
                tol: 0.0,
            });
            let rail = solid.edges.len() - 1;
            fresh.insert(rail);
            // Inside its own face all the way, with nothing cut off.
            let face = part.faces[i];
            let own = solid.edges[rail].clone();
            dec.charge_work(8 + before.faces[face].loops.iter().flatten().count() as u64)?;
            clear(&read, &side_of(part), i, &own, &beside_run).map_err(|why| kind.large(why))?;
            for l in 0..solid.faces[face].loops.len() {
                let Some(place) = solid.faces[face].loops[l]
                    .iter()
                    .position(|u| u.edge == part.edge)
                else {
                    continue;
                };
                let forward = solid.faces[face].loops[l][place].forward;
                row_uses.push(Use {
                    edge: rail,
                    forward: !forward,
                });
                // The neighbours' new lengths lead to the rail and from it.
                let piece = |k: usize| {
                    growth
                        .iter()
                        .find(|(m, end, side, _)| (*m, *end, *side) == (n, k, i))
                        .map(|(.., piece)| *piece)
                };
                let (from, to) = if forward { (0, 1) } else { (1, 0) };
                let rail_use = Use {
                    edge: rail,
                    forward,
                };
                let [start, stop] = solid.run(rail_use);
                let mut path = Vec::new();
                if let Some(piece) = piece(from) {
                    let forward = solid.edges[piece].ends[1] == start;
                    path.push(Use {
                        edge: piece,
                        forward,
                    });
                }
                path.push(rail_use);
                if let Some(piece) = piece(to) {
                    let forward = solid.edges[piece].ends[0] == stop;
                    path.push(Use {
                        edge: piece,
                        forward,
                    });
                }
                solid.faces[face].loops[l].splice(place..=place, path);
            }
        }
        let [first, second] = row_uses[..] else {
            return Err(kind.end("the edge is not used once by each of its faces"));
        };
        // The strip's own boundary: a rail, a cap, the other rail, a cap.
        let loops = match caps[n] {
            [Some(low), high] => {
                let high = high.unwrap_or(low);
                let mut row = vec![first];
                let mut at = solid.run(first)[1];
                let mut rest = if first.forward {
                    [high, low]
                } else {
                    [low, high]
                };
                for step in 0..2 {
                    let cap = rest[0];
                    rest.swap(0, 1);
                    let ends = solid.edges[cap].ends;
                    let forward = ends[0] == at;
                    if !forward && ends[1] != at {
                        return Err(kind.end("the strip's ends do not close"));
                    }
                    row.push(Use { edge: cap, forward });
                    at = ends[usize::from(forward)];
                    if step == 0 {
                        if solid.run(second)[0] != at {
                            return Err(kind.end("the strip's sides do not close"));
                        }
                        row.push(second);
                        at = solid.run(second)[1];
                    }
                }
                vec![row]
            }
            _ => vec![vec![first], vec![second]],
        };
        let names = part.faces.map(|f| before.faces[f].origins.clone());
        let mut origins = Vec::new();
        'pairs: for a in &names[0] {
            for b in &names[1] {
                if let Ok(edge) = EdgeName::new(a.clone(), b.clone()) {
                    origins.push(Origin {
                        step: step.clone(),
                        role: match kind {
                            Blend::Round(_) => Role::Blend { edge },
                            Blend::Bevel(_) => Role::Bevel { edge },
                        },
                    });
                    break 'pairs;
                }
            }
        }
        solid.faces.push(Face {
            surface: Arc::clone(&part.strip.surface),
            same: part.strip.same,
            loops,
            points: Vec::new(),
            origins,
            tol: 0.0,
            body: before.faces[part.faces[0]].body,
        });
    }
    // Each end's cap, between the two edges beside it.
    for (face, v, [x, y], grown) in inserts {
        let cap = parts
            .iter()
            .zip(&caps)
            .find_map(|(part, caps)| {
                (0..2).find_map(|k| {
                    (before.edges[part.edge].ends[k] == v)
                        .then(|| caps[k])
                        .flatten()
                })
            })
            .ok_or_else(|| kind.end("an end of the strip has no edge"))?;
        let mut done = false;
        for l in 0..solid.faces[face].loops.len() {
            let row = before.faces[face].loops[l].clone();
            for k in 0..row.len() {
                let (one, two) = (row[k], row[(k + 1) % row.len()]);
                let pair = [one.edge, two.edge];
                if done || before.run(one)[1] != v || (pair != [x, y] && pair != [y, x]) {
                    continue;
                }
                let Some(place) = solid.faces[face].loops[l].iter().position(|u| *u == one) else {
                    continue;
                };
                let mut path = [grown[0], Some(cap), grown[1]];
                if pair == [y, x] {
                    path.reverse();
                }
                let mut at = solid.run(one)[1];
                let mut uses = Vec::new();
                for edge in path.into_iter().flatten() {
                    let ends = solid.edges[edge].ends;
                    let forward = ends[0] == at;
                    if !forward && ends[1] != at {
                        return Err(kind.end("the face at the end of the strip does not close"));
                    }
                    at = ends[usize::from(forward)];
                    uses.push(Use { edge, forward });
                }
                solid.faces[face].loops[l].splice(place + 1..place + 1, uses);
                done = true;
            }
        }
        if !done {
            return Err(kind.end("the face at the end of the strip does not close"));
        }
    }
    Ok(parts.iter().map(|part| part.faces).collect())
}

/// Whether a contact curve keeps inside its face, and leaves every other edge
/// of the face on the side that is kept.
fn clear(
    read: &Read<'_>,
    side: &Side<'_>,
    i: usize,
    rail: &Edge,
    beside: &BTreeSet<usize>,
) -> Result<(), String> {
    let face = side.faces[i];
    let off = || "the strip runs off a face beside the edge".to_owned();
    // No edge of the face meets the curve between its ends, as read below, so
    // it keeps to one side of them all.
    let at = rail.curve.samples(rail.range);
    let mut inside = false;
    for t in &at[1..at.len() - 1] {
        match read.place(face, rail.curve.point(*t), 1e-7) {
            Place::In => inside = true,
            // Near its ends the curve is on the edges that it ends on.
            Place::On(_) => {}
            Place::Out => return Err(off()),
        }
    }
    if !inside {
        return Err(off());
    }
    let chords = Chords::of(rail, 1e-3);
    for u in read.solid.faces[face].loops.iter().flatten() {
        if beside.contains(&u.edge) {
            continue;
        }
        let e = &read.solid.edges[u.edge];
        let other = &read.chords[u.edge];
        if !chords.bounds.grown(1e-6).meets(&other.bounds) {
            continue;
        }
        let slack = 2.0 * (chords.sag + other.sag) + 1e-7;
        for a in 0..chords.p.len() - 1 {
            for b in 0..other.p.len() - 1 {
                let (gap, s, t) =
                    chord_gap([chords.p[a], chords.p[a + 1]], [other.p[b], other.p[b + 1]]);
                if gap <= slack
                    && meet(
                        rail,
                        e,
                        [
                            chords.t[a] + s * (chords.t[a + 1] - chords.t[a]),
                            other.t[b] + t * (other.t[b + 1] - other.t[b]),
                        ],
                        1e-7,
                    )
                    .is_some()
                {
                    return Err(off());
                }
            }
        }
    }
    Ok(())
}

/// Moves the end of an edge beside the run to the point where a contact curve
/// meets the face at the run's end. The edge shrinks, or grows where the strip
/// ends on a step. A fitted edge has no curve past its end, so it grows by a
/// piece of its own, which is returned.
#[allow(clippy::too_many_arguments)]
fn end_on(
    solid: &mut Solid,
    before: &Solid,
    rail: &Curve,
    [from, to]: [f64; 2],
    [own_face, end]: [&Surface; 2],
    edge: usize,
    v: usize,
    slack: f64,
    kind: &Blend,
    dec: &mut Decider,
) -> Result<(usize, Option<usize>), Refusal> {
    let mut t = from;
    let mut held = false;
    for _ in 0..50 {
        let (p, d) = rail.at(t);
        let foot = end.foot(p, None);
        let slope = dot(foot.normal, d);
        if slope.abs() < 1e-9 * norm(d) {
            break;
        }
        // One step goes no farther than the edge is long.
        let step = (foot.signed / slope).clamp(-(to - from).abs(), (to - from).abs());
        t -= step;
        held = foot.signed.abs() < 1e-9;
        if held && step.abs() * norm(d) < 1e-12 {
            break;
        }
    }
    if !held {
        return Err(kind.end("the strip does not reach the face at its end"));
    }
    let p = rail.point(t);
    let e = &before.edges[edge];
    let k = usize::from(e.ends[0] != v);
    let (own, far) = (e.range[k], e.range[1 - k]);
    let at = e.curve.refine(p, e.curve.project(p, own), None);
    solid.vertices.push(Vertex { p, tol: 0.0 });
    let made = solid.vertices.len() - 1;
    let grows = (at - own) * (far - own) < 0.0;
    if grows && matches!(*e.curve, Curve::Spline(_)) {
        let corner = before.vertices[v].p;
        let piece = between(own_face, end, [p, corner], mid(p, corner), dec)?
            .ok_or_else(|| kind.end("the edge beside the strip cannot be lengthened"))?;
        solid.edges.push(Edge {
            curve: Arc::new(piece.curve),
            range: piece.range,
            ends: [made, v],
            tol: 0.0,
        });
        return Ok((made, Some(solid.edges.len() - 1)));
    }
    let gap = dist(e.curve.point(at), p);
    if gap > slack {
        return Err(kind.end(format!(
            "the strip misses the edge beside it by {gap:.2e} mm"
        )));
    }
    solid.vertices[made].tol = gap;
    if (far - at) * (far - own) <= 0.0 {
        let l = dist(e.curve.point(own), e.curve.point(far));
        return Err(kind.large(format!(
            "the strip runs past the whole of a neighbouring edge {l:.4} mm long"
        )));
    }
    // The other end may have moved already.
    let own = &mut solid.edges[edge];
    own.range[k] = at;
    own.ends[k] = made;
    if own.range[1] <= own.range[0] {
        return Err(kind.large("two strips meet on an edge between them"));
    }
    Ok((made, None))
}

/// The section's own arc or line between its two points, and whether it runs
/// from the second to the first.
fn square(section: &Section, ends: [V; 2], kind: &Blend) -> Option<(Curve, [f64; 2], bool)> {
    match kind {
        Blend::Bevel(_) => {
            let d = unit(sub(ends[1], ends[0]))?;
            Some((
                Curve::Line { o: ends[0], d },
                [0.0, dist(ends[0], ends[1])],
                false,
            ))
        }
        Blend::Round(r) => {
            let x = sub(section.q[0], section.c);
            let z = cross(x, sub(section.q[1], section.c));
            let f = Frame::new(section.c, z, Some(x))?;
            let curve = Curve::circle(f, *r);
            let t = curve.project(ends[1], 1.0);
            let t = t.rem_euclid(std::f64::consts::TAU);
            Some((curve, [0.0, t], false))
        }
    }
}

/// The curve a strip shares with the face at its end, between two points.
fn cap_on(
    strip: &Surface,
    end: &Surface,
    ends: [V; 2],
    near: V,
    kind: &Blend,
    dec: &mut Decider,
) -> Result<(Curve, [f64; 2], bool), Refusal> {
    let mut place = Bounds::EMPTY;
    for p in ends {
        place.take(p);
    }
    place.take(near);
    let place = place.grown(0.5 * place.size() + 0.1 * kind.reach());
    if let Surface::Patch(patch) = strip {
        return across(patch, end, ends)
            .map(|(curve, range)| (curve, range, false))
            .ok_or_else(|| {
                kind.end("the strip does not meet the face at its end along one curve")
            });
    }
    if !has_closed_form(strip, end, &place) {
        return between(strip, end, ends, near, dec)?
            .map(|s| (s.curve, s.range, false))
            .ok_or_else(|| {
                kind.end("the strip does not meet the face at its end along one curve")
            });
    }
    let found = sections(strip, end, &place, &ends, dec)?.curves;
    let mut best: Option<(f64, Curve, [f64; 2], bool)> = None;
    for s in found {
        let at = ends.map(|p| s.curve.project(p, 0.5 * (s.range[0] + s.range[1])));
        if (0..2).any(|i| dist(s.curve.point(at[i]), ends[i]) > 1e-5) {
            continue;
        }
        let turned = at[1] < at[0];
        let (low, high) = if turned {
            (at[1], at[0])
        } else {
            (at[0], at[1])
        };
        let mut spans = vec![([low, high], turned)];
        if let (true, Some(period)) = (s.closed, s.curve.period()) {
            spans.push(([high, low + period], !turned));
        }
        for (range, turned) in spans {
            if range[1] - range[0] <= 0.0 {
                continue;
            }
            let gap = dist(s.curve.point(0.5 * (range[0] + range[1])), near);
            if best.as_ref().is_none_or(|b| gap < b.0) {
                best = Some((gap, s.curve.clone(), range, turned));
            }
        }
    }
    best.map(|(_, curve, range, turned)| (curve, range, turned))
        .ok_or_else(|| kind.end("the strip does not meet the face at its end along one curve"))
}

/// The curve a fitted strip shares with the face at its end, read along the
/// strip at each place across it.
fn across(strip: &Patch, end: &Surface, ends: [V; 2]) -> Option<(Curve, [f64; 2])> {
    let [[low, high], _] = strip.domain();
    let first = Surface::Patch(strip.clone()).foot(ends[0], None).uv[0];
    let last = Surface::Patch(strip.clone()).foot(ends[1], None).uv[0];
    let at = |v: f64| -> Option<Node<3>> {
        let mut t = first + v * (last - first);
        for _ in 0..40 {
            let (p, dt, _) = strip.at([t, v]);
            let foot = end.foot(p, None);
            let slope = dot(foot.normal, dt);
            if slope.abs() < 1e-9 {
                return None;
            }
            let next = (t - foot.signed / slope).clamp(low, high);
            let moved = (next - t).abs();
            t = next;
            if moved < 1e-14 * (1.0 + t.abs()) {
                break;
            }
        }
        let (p, dt, dv) = strip.at([t, v]);
        let foot = end.foot(p, None);
        if foot.signed.abs() > 1e-7 {
            return None;
        }
        let run = -dot(foot.normal, dv) / dot(foot.normal, dt);
        let d = add(mul(dt, run), dv);
        Some(Node { t: v, p, d: [d, d] })
    };
    let mut nodes = (0..=4)
        .map(|k| at(f64::from(k) / 4.0))
        .collect::<Option<Vec<_>>>()?;
    for _ in 0..7 {
        let fit = Spline::hermite(&nodes);
        let mut more = Vec::with_capacity(nodes.len());
        let mut grown = false;
        for pair in nodes.windows(2) {
            more.push(pair[0]);
            let middle = 0.5 * (pair[0].t + pair[1].t);
            let want = at(middle)?;
            if dist(fit.at(middle).0, want.p) > FIT {
                more.push(want);
                grown = true;
            }
        }
        more.push(nodes[nodes.len() - 1]);
        if !grown {
            return Some((Curve::Spline(fit), [0.0, 1.0]));
        }
        nodes = more;
    }
    None
}
