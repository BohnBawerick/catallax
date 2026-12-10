//! Exact source repairs tried only after a body's strict build refuses.
//!
//! Each repair rewrites the retained definition of one body, never the source
//! bytes, and the strict builder then checks the result as it checks any
//! source. If that retry refuses, the previous admission outcome stands.
//!
//! The repairs follow the import notes of SolidCraft's solidcore reader
//! (Apache-2.0); the code here is Catallax's own.

use std::collections::{BTreeMap, BTreeSet};

use catallax_numbers::{Decider, Rational, Refusal, Sign};
use catallax_shapes::spline_tools::RationalSplineSurface;
use serde::Serialize;

use crate::{Face, FaceLoop, OrientedEdge, StepFile, Surface};

/// One exact change to a body's retained source definition.
#[derive(Clone, Debug, PartialEq, Eq, Serialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum SourceRepair {
    /// Bounds of one face that touch at single vertices, joined into one loop
    /// that passes each such vertex twice. ISO 10303-42 lets an edge loop
    /// pass a vertex twice but gives distinct bounds of a face no common
    /// vertex. No geometry changes.
    JoinedTouchingLoops {
        /// The face, by its source entity name.
        face: String,
        /// The vertices the bounds touched at.
        vertices: Vec<String>,
    },
    /// A spline patch continued past one end of its knot range, as its end
    /// span's polynomial over a longer interval, to reach the face's
    /// corners. The patch is unchanged on its old range.
    ExtendedPatch {
        /// The face, by its source entity name.
        face: String,
        /// The patch end that moved.
        side: PatchSide,
        /// How far it moved, as an exact share of that end span.
        share_of_end_span: String,
    },
    /// A face left out of a body the strict build refused. The other faces
    /// make an open surface body.
    LeftOutFace {
        /// The face, by its source entity name.
        face: String,
        /// The refusal that named it.
        refusal: String,
    },
}

/// One end of a patch's parameter rectangle.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum PatchSide {
    /// The low end of u.
    UMin,
    /// The high end of u.
    UMax,
    /// The low end of v.
    VMin,
    /// The high end of v.
    VMax,
}

impl PatchSide {
    fn direction(self) -> usize {
        match self {
            Self::UMin | Self::UMax => 0,
            Self::VMin | Self::VMax => 1,
        }
    }
    fn high(self) -> bool {
        matches!(self, Self::UMax | Self::VMax)
    }
}

/// The farthest a patch end moves: one twentieth of its end span.
const MAX_SHARE_DENOMINATOR: i64 = 20;

/// The body's definition with every exact repair that applies, or `None`
/// where none does.
pub(super) fn repaired(
    mut file: StepFile,
    dec: &mut Decider,
) -> Result<Option<(StepFile, Vec<SourceRepair>)>, Refusal> {
    let mut repairs = Vec::new();
    let [solid] = file.solids.as_mut_slice() else {
        return Ok(None);
    };
    if !file.surface_models.is_empty() {
        return Ok(None);
    }
    for face in &mut solid.faces {
        dec.charge_work(1)?;
        if let Some(repair) = join_touching_loops(face, dec)? {
            repairs.push(repair);
        }
        repairs.extend(extend_patch(face, dec)?);
    }
    Ok((!repairs.is_empty()).then_some((file, repairs)))
}

fn start(edge: &OrientedEdge) -> &str {
    if edge.forward {
        &edge.start.name
    } else {
        &edge.end.name
    }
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
fn join_touching_loops(
    face: &mut Face,
    dec: &mut Decider,
) -> Result<Option<SourceRepair>, Refusal> {
    let bounds: Vec<usize> = (0..face.loops.len())
        .filter(|&i| !face.loops[i].edges.is_empty())
        .collect();
    if bounds.len() < 2 {
        return Ok(None);
    }
    let walks: Vec<Vec<OrientedEdge>> = bounds.iter().map(|&i| walk(&face.loops[i])).collect();
    dec.charge_work(walks.iter().map(Vec::len).sum::<usize>() as u64)?;
    let mut passes: BTreeMap<&str, Vec<(usize, usize)>> = BTreeMap::new();
    for (w, uses) in walks.iter().enumerate() {
        for (k, edge) in uses.iter().enumerate() {
            passes.entry(start(edge)).or_default().push((w, k));
        }
    }
    let mut parent: Vec<usize> = (0..walks.len()).collect();
    let mut partner = BTreeMap::new();
    let mut touched = Vec::new();
    for (vertex, at) in &passes {
        if at.iter().all(|pass| pass.0 == at[0].0) {
            // A bound through one of its own vertices twice touches no other.
            continue;
        }
        let &[a, b] = at.as_slice() else {
            return Ok(None);
        };
        let (ra, rb) = (root(&mut parent, a.0), root(&mut parent, b.0));
        if ra == rb {
            return Ok(None);
        }
        parent[rb] = ra;
        partner.insert(a, b);
        partner.insert(b, a);
        touched.push((*vertex).to_string());
    }
    if touched.is_empty() {
        return Ok(None);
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
        dec.charge_work(uses.len() as u64)?;
        let Some(first) = uses.iter().position(|edge| passes[start(edge)].len() == 1) else {
            return Ok(None);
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
    Ok(Some(SourceRepair::JoinedTouchingLoops {
        face: face.name.clone(),
        vertices: touched,
    }))
}

type Homogeneous = [Rational; 4];

/// A patch's control lines along one direction, one per index across, in
/// weighted coordinates.
fn lines(surface: &RationalSplineSurface, direction: usize) -> Vec<Vec<Homogeneous>> {
    let [nu, nv] = surface.control_count();
    let point = |iu: usize, iv: usize| {
        let i = iu * nv + iv;
        let w = &surface.weights()[i];
        let [x, y, z] = &surface.controls()[i];
        [x * w, y * w, z * w, w.clone()]
    };
    if direction == 0 {
        (0..nv)
            .map(|iv| (0..nu).map(|iu| point(iu, iv)).collect())
            .collect()
    } else {
        (0..nu)
            .map(|iu| (0..nv).map(|iv| point(iu, iv)).collect())
            .collect()
    }
}

/// The patch with these control lines along `direction` and these knots
/// there, or `None` where a weight is not positive.
fn from_lines(
    template: &RationalSplineSurface,
    direction: usize,
    lines: &[Vec<Homogeneous>],
    knots: Vec<Rational>,
    dec: &Decider,
) -> Result<Option<RationalSplineSurface>, Refusal> {
    let along = lines[0].len();
    let across = lines.len();
    let count = if direction == 0 {
        [along, across]
    } else {
        [across, along]
    };
    let mut controls = Vec::with_capacity(along * across);
    let mut weights = Vec::with_capacity(along * across);
    for iu in 0..count[0] {
        for iv in 0..count[1] {
            let h = if direction == 0 {
                &lines[iv][iu]
            } else {
                &lines[iu][iv]
            };
            if h[3].sign() != Sign::Positive {
                return Ok(None);
            }
            controls.push([&h[0] / &h[3], &h[1] / &h[3], &h[2] / &h[3]]);
            weights.push(h[3].clone());
        }
    }
    let mut all = [template.knots()[0].to_vec(), template.knots()[1].to_vec()];
    all[direction] = knots;
    RationalSplineSurface::new(template.degrees(), all, count, controls, weights, dec).map(Some)
}

fn lerp(a: &Homogeneous, b: &Homogeneous, s: &Rational) -> Homogeneous {
    std::array::from_fn(|k| &a[k] + &(s * &(&b[k] - &a[k])))
}

/// A Bezier line's polynomial over local parameters [0, s] for s past 1, or
/// [s, 1] for s below 0, by de Casteljau's algorithm at s.
fn continued(line: &[Homogeneous], s: &Rational, high: bool) -> Vec<Homogeneous> {
    let mut level = line.to_vec();
    let mut out = Vec::with_capacity(line.len());
    loop {
        out.push(if high {
            level[0].clone()
        } else {
            level[level.len() - 1].clone()
        });
        if level.len() == 1 {
            break;
        }
        level = level.windows(2).map(|p| lerp(&p[0], &p[1], s)).collect();
    }
    if !high {
        out.reverse();
    }
    out
}

fn evaluate(line: &[[f64; 4]], s: f64) -> [f64; 3] {
    let mut level = line.to_vec();
    while level.len() > 1 {
        level = level
            .windows(2)
            .map(|p| std::array::from_fn(|k| p[0][k] + s * (p[1][k] - p[0][k])))
            .collect();
    }
    let h = level[0];
    [h[0] / h[3], h[1] / h[3], h[2] / h[3]]
}

/// The simplest fraction within `eps` of `x`, from its continued fraction.
fn simplest_near(x: f64, eps: f64) -> Option<Rational> {
    let (mut h0, mut h1, mut k0, mut k1) = (0i128, 1i128, 1i128, 0i128);
    let mut r = x;
    for _ in 0..40 {
        let a = r.floor();
        if !a.is_finite() || a.abs() > 1e15 {
            return None;
        }
        let a = a as i128;
        (h0, h1) = (h1, a.checked_mul(h1)?.checked_add(h0)?);
        (k0, k1) = (k1, a.checked_mul(k1)?.checked_add(k0)?);
        if ((h1 as f64) / (k1 as f64) - x).abs() <= eps {
            return Rational::from_ratio(i64::try_from(h1).ok()?, i64::try_from(k1).ok()?);
        }
        let f = r - a as f64;
        if f == 0.0 {
            return None;
        }
        r = 1.0 / f;
    }
    None
}

fn search_parameter(
    line: &[[f64; 4]],
    target: &[Rational; 3],
    high: bool,
    limit: &Rational,
    dec: &mut Decider,
) -> Result<Option<Rational>, Refusal> {
    let share = limit.to_f64_nearest();
    let (lo, hi) = if high {
        (1.0, 1.0 + share)
    } else {
        (-share, 0.0)
    };
    let p = target.each_ref().map(Rational::to_f64_nearest);
    let work = (line.len() * line.len()) as u64;
    let mut distance = |s: f64| {
        dec.charge_work(work)?;
        let q = evaluate(line, s);
        Ok::<_, Refusal>((0..3).map(|k| (q[k] - p[k]).powi(2)).sum::<f64>())
    };
    let samples = 64;
    let step = (hi - lo) / samples as f64;
    let mut best = lo;
    let mut closest = distance(best)?;
    for i in 1..=samples {
        let point = lo + step * i as f64;
        let candidate = distance(point)?;
        if candidate.total_cmp(&closest).is_lt() {
            best = point;
            closest = candidate;
        }
    }
    let (mut a, mut b) = ((best - step).max(lo), (best + step).min(hi));
    for _ in 0..200 {
        let (m1, m2) = (a + (b - a) / 3.0, b - (b - a) / 3.0);
        if distance(m1)? < distance(m2)? {
            b = m2;
        } else {
            a = m1;
        }
    }
    Ok(simplest_near((a + b) / 2.0, 1e-9))
}

/// The local parameter past the line's end at which it passes exactly
/// through one of `targets`, no more than the allowed share past it.
fn reach(
    line: &[Homogeneous],
    targets: &[[Rational; 3]],
    high: bool,
    limit: &Rational,
    dec: &mut Decider,
) -> Result<Option<Rational>, Refusal> {
    let [a, rest @ .., b] = line else {
        return Ok(None);
    };
    dec.charge_work(line.len() as u64)?;
    let linear = rest.iter().enumerate().all(|(i, control)| {
        let t =
            Rational::from_ratio((i + 1) as i64, (line.len() - 1) as i64).expect("nonzero degree");
        lerp(a, b, &t) == *control
    });
    let approx = if !linear {
        dec.charge_work(line.len() as u64)?;
        line.iter()
            .map(|h| h.each_ref().map(Rational::to_f64_nearest))
            .collect()
    } else {
        Vec::new()
    };
    for target in targets {
        let parameter = if linear {
            dec.charge_work(3)?;
            let weight_delta = &b[3] - &a[3];
            (0..3).find_map(|k| {
                let offset = &(&target[k] * &a[3]) - &a[k];
                let slope = &(&b[k] - &a[k]) - &(&target[k] * &weight_delta);
                offset.checked_div(&slope)
            })
        } else {
            search_parameter(&approx, target, high, limit, dec)?
        };
        let Some(s) = parameter else {
            continue;
        };
        let past = if high { &s - &Rational::one() } else { -&s };
        if past.sign() != Sign::Positive || &past > limit {
            continue;
        }
        dec.charge_work((line.len() * line.len()) as u64)?;
        let grown = continued(line, &s, high);
        let end = if high {
            &grown[grown.len() - 1]
        } else {
            &grown[0]
        };
        if end[3].sign() == Sign::Positive && (0..3).all(|k| end[k] == &target[k] * &end[3]) {
            return Ok(Some(s));
        }
    }
    Ok(None)
}

/// Continues a face's spline patch past its knot range where the face's
/// corners lie exactly on the continued patch, at most a twentieth of the
/// end span past it. Faces with other bounds, closed directions and patches
/// whose corners already meet the face are left alone.
fn extend_patch(face: &mut Face, dec: &mut Decider) -> Result<Vec<SourceRepair>, Refusal> {
    let Surface::BSpline(spline) = &mut face.surface else {
        return Ok(Vec::new());
    };
    let [boundary] = face.loops.as_slice() else {
        return Ok(Vec::new());
    };
    if boundary.edges.len() != 4 {
        return Ok(Vec::new());
    }
    let mut corners: Vec<[Rational; 3]> = Vec::new();
    for edge in &boundary.edges {
        for vertex in [&edge.start, &edge.end] {
            if !corners.contains(&vertex.point) {
                corners.push(vertex.point.clone());
            }
        }
    }
    let patch_corners = |surface: &RationalSplineSurface| {
        let [nu, nv] = surface.control_count();
        [0, (nu - 1) * nv, nu * nv - 1, nv - 1].map(|i| surface.controls()[i].clone())
    };
    let mut surface = spline.geometry.clone().into_clamped(dec)?;
    if patch_corners(&surface).iter().all(|c| corners.contains(c)) {
        return Ok(Vec::new());
    }
    let mut repairs = Vec::new();
    let sides = [
        PatchSide::UMin,
        PatchSide::UMax,
        PatchSide::VMin,
        PatchSide::VMax,
    ];
    let original_spans = sides.map(|side| {
        let [a, b] = end_span(&surface, side);
        b - a
    });
    for (side, original_span) in sides.into_iter().zip(original_spans) {
        if spline.closed[side.direction()] == Some(true) {
            continue;
        }
        let Some((extended, share)) = extend_side(&surface, side, &original_span, &corners, dec)?
        else {
            continue;
        };
        surface = extended;
        repairs.push(SourceRepair::ExtendedPatch {
            face: face.name.clone(),
            side,
            share_of_end_span: share.to_string(),
        });
    }
    if !repairs.is_empty() {
        spline.geometry = surface;
    }
    Ok(repairs)
}

fn sub_patch(
    surface: &RationalSplineSurface,
    direction: usize,
    bounds: [&Rational; 2],
    dec: &Decider,
) -> Result<RationalSplineSurface, Refusal> {
    let mut domain = surface.domain();
    domain[direction] = bounds;
    surface.extracted(domain, dec)
}

fn end_span(surface: &RationalSplineSurface, side: PatchSide) -> [&Rational; 2] {
    let direction = side.direction();
    let [lo, hi] = surface.domain()[direction];
    let knots = surface.knots()[direction];
    if side.high() {
        [knots.iter().rev().find(|k| *k < hi).unwrap_or(lo), hi]
    } else {
        [lo, knots.iter().find(|k| *k > lo).unwrap_or(hi)]
    }
}

fn extend_side(
    surface: &RationalSplineSurface,
    side: PatchSide,
    original_span: &Rational,
    corners: &[[Rational; 3]],
    dec: &mut Decider,
) -> Result<Option<(RationalSplineSurface, Rational)>, Refusal> {
    let direction = side.direction();
    let high = side.high();
    let degree = surface.degrees()[direction];
    let [lo, hi] = surface.domain()[direction];
    let [a, b] = end_span(surface, side);
    let span = sub_patch(surface, direction, [a, b], dec)?;
    let span_lines = lines(&span, direction);
    if span_lines.is_empty() || span_lines[0].len() != degree + 1 {
        return Ok(None);
    }
    dec.charge_work((span_lines.len() * span_lines[0].len()) as u64)?;
    // Both boundary lines across must reach a face corner at the same parameter.
    let length = b - a;
    let limit = original_span / &(&length * &Rational::from(MAX_SHARE_DENOMINATOR));
    let first = reach(&span_lines[0], corners, high, &limit, dec)?;
    let last = reach(
        &span_lines[span_lines.len() - 1],
        corners,
        high,
        &limit,
        dec,
    )?;
    let (Some(s), Some(t)) = (first, last) else {
        return Ok(None);
    };
    if s != t {
        return Ok(None);
    }
    dec.charge_work((span_lines.len() * (degree + 1) * (degree + 1)) as u64)?;
    let grown: Vec<Vec<Homogeneous>> = span_lines
        .iter()
        .map(|line| continued(line, &s, high))
        .collect();
    let end = a + &(&s * &length);
    let distance = if high { &end - b } else { a - &end };
    let share = &distance / original_span;
    // The rest of the patch joins the grown end span with the joint knot at
    // multiplicity `degree`: the rest's last control line and the span's
    // first are the same line of the patch.
    let (inner_lo, inner_hi) = if high { (lo, a) } else { (b, hi) };
    let (merged_lines, merged_knots) = if inner_lo == inner_hi {
        let knots: Vec<Rational> = if high {
            std::iter::repeat_n(a.clone(), degree + 1)
                .chain(std::iter::repeat_n(end.clone(), degree + 1))
                .collect()
        } else {
            std::iter::repeat_n(end.clone(), degree + 1)
                .chain(std::iter::repeat_n(b.clone(), degree + 1))
                .collect()
        };
        (grown, knots)
    } else {
        let rest = sub_patch(surface, direction, [inner_lo, inner_hi], dec)?;
        let rest_lines = lines(&rest, direction);
        let rest_knots = rest.knots()[direction];
        if rest_lines.len() != grown.len() {
            return Ok(None);
        }
        let mut merged = Vec::with_capacity(rest_lines.len());
        for (r, g) in rest_lines.iter().zip(&grown) {
            dec.charge_work((r.len() + g.len()) as u64)?;
            let (joint_rest, joint_grown) = if high {
                (&r[r.len() - 1], &g[0])
            } else {
                (&r[0], &g[g.len() - 1])
            };
            if joint_rest != joint_grown {
                return Ok(None);
            }
            merged.push(if high {
                r.iter().chain(&g[1..]).cloned().collect::<Vec<_>>()
            } else {
                g[..g.len() - 1].iter().chain(r).cloned().collect()
            });
        }
        let knots = if high {
            rest_knots[..rest_knots.len() - (degree + 1)]
                .iter()
                .cloned()
                .chain(std::iter::repeat_n(a.clone(), degree))
                .chain(std::iter::repeat_n(end.clone(), degree + 1))
                .collect()
        } else {
            std::iter::repeat_n(end.clone(), degree + 1)
                .chain(std::iter::repeat_n(b.clone(), degree))
                .chain(rest_knots[degree + 1..].iter().cloned())
                .collect()
        };
        (merged, knots)
    };
    let Some(extended) = from_lines(&span, direction, &merged_lines, merged_knots, dec)? else {
        return Ok(None);
    };
    Ok(Some((extended, share)))
}
