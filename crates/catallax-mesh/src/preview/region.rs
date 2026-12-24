//! One face of an approximate part, drawn from its boundary on its carrier:
//! seams and poles opened, holes brought to the face's turn, the inside
//! triangulated within the chord target and checked to be covered once.
use std::{cell::RefCell, collections::BTreeMap};

use catallax_numbers::{Decider, Refusal};
use spade::Triangulation;

use super::imported::{
    Cdt, FaceOutput, Node, SurfaceSamples, finish_face, insert, off_chord, push, seed_rectangles,
};
use crate::{PreviewMesh, PreviewOptions};

type P = [f64; 3];
type Uv = [f64; 2];

/// The finite limits of a carrier's chart along each axis.
pub(super) type Limits = [Option<[f64; 2]>; 2];

pub(super) fn failure(detail: impl Into<String>) -> Refusal {
    Refusal::new("mesh.tolerant-preview-unresolved", detail)
}
pub(super) fn distance(a: P, b: P) -> f64 {
    (0..3).fold(0.0, |norm, axis| norm.hypot(a[axis] - b[axis]))
}

/// A face as its boundary gives it.
pub(super) struct Region<'a> {
    pub name: &'a str,
    pub same_sense: bool,
    /// Each boundary in its own direction, which keeps the face on its left,
    /// from a node back to the same mesh point, and how far that point may lie
    /// from the carrier.
    pub boundaries: Vec<(Vec<Node>, f64)>,
    /// The point a VERTEX_LOOP closes the face at, and its tolerance.
    pub vertex: Option<(usize, f64)>,
    /// The chart limits that bound a face with no boundary.
    pub natural: Option<[[f64; 2]; 2]>,
    pub periods: [Option<f64>; 2],
    pub limits: Limits,
    /// Whether the nodes may lie off the carrier. See [`FaceOutput`].
    pub off_carrier_nodes: bool,
    pub skip_collapsed: bool,
}

/// Whether a chord between two parameter points bends off its own line in
/// space by more than the face's triangles may miss it.
pub(super) fn bends(
    carrier: &impl SurfaceSamples,
    [from, to]: [Uv; 2],
    chord: f64,
    dec: &mut Decider,
) -> Result<bool, Refusal> {
    let middle = std::array::from_fn(|i| (from[i] + to[i]) * 0.5);
    let ends = [carrier.position(from, dec)?, carrier.position(to, dec)?];
    Ok(off_chord(carrier.position(middle, dec)?, ends) > chord * 0.25)
}

/// Draws a face. Where its boundary's chords cross in the chart, `split` is
/// given them, and says whether it asked for a finer boundary: the face is
/// then left undrawn, for the pass that has one. The answer says whether the
/// face was drawn against its boundary, for [`face_alike`].
pub(super) fn draw(
    region: Region<'_>,
    carrier: &impl SurfaceSamples,
    mut split: impl FnMut(&[Vec<Node>], &mut Decider) -> Result<bool, Refusal>,
    mesh: &mut PreviewMesh<String, String>,
    options: &PreviewOptions,
    dec: &mut Decider,
) -> Result<Option<bool>, Refusal> {
    let start = mesh.triangles.len();
    let chord = options.chord_tolerance.to_f64_nearest();
    let periods = region.periods;
    let borders: Vec<Vec<usize>> = region
        .boundaries
        .iter()
        .map(|(nodes, _)| nodes.iter().map(|node| node.mesh).collect())
        .collect();
    let mut loops: Vec<Vec<Node>> = Vec::new();
    let mut winding: Vec<Vec<Node>> = Vec::new();
    for (mut nodes, reach) in region.boundaries {
        let [first, last] = [nodes[0], nodes[nodes.len() - 1]];
        let winds = periods.into_iter().enumerate().any(|(axis, period)| {
            period.is_some_and(|period| {
                let delta = last.uv[axis] - first.uv[axis];
                let turns = (delta / period).round();
                turns.abs() >= 1.0 && (delta - turns * period).abs() <= period * 1e-6
            })
        });
        if winds {
            match open_at_pole(&nodes, periods, carrier, reach.max(chord), dec)? {
                Some(ring) => loops.push(ring),
                None => winding.push(nodes),
            }
        } else {
            nodes.pop();
            loops.push(nodes);
        }
    }
    let natural = region.natural.or_else(|| {
        if !winding.is_empty() || loops.is_empty() {
            return None;
        }
        around_holes(&loops, region.same_sense, periods, region.limits)
    });
    if let Some(bounds) = natural {
        loops.push(domain_loop(carrier, bounds, mesh, options, dec)?);
    }
    if winding.len() == 1 {
        let rim = winding.remove(0);
        let closed = cut_to_pole(
            mesh,
            rim.clone(),
            &loops,
            region.limits,
            periods,
            carrier,
            (region.same_sense, region.vertex),
            options,
            dec,
        );
        loops.push(match (closed, region.vertex) {
            (Ok(ring), _) => ring,
            (Err(reason), Some(vertex)) if !control(&reason) => close_at_vertex(
                mesh,
                rim,
                &loops,
                periods,
                region.limits,
                carrier,
                vertex,
                options,
                dec,
            )?,
            (Err(reason), _) => return Err(reason),
        });
    } else if !winding.is_empty() {
        let ring = cut_band(winding, &loops, carrier, mesh, options, dec)?;
        loops.push(ring);
    }
    gather(&mut loops, periods);
    let first = loops
        .first()
        .and_then(|nodes| nodes.first())
        .ok_or_else(|| failure("face has no sampled parameter region"))?;
    let mut bounds = [first.uv; 2];
    for node in loops.iter().flatten() {
        for axis in 0..2 {
            bounds[0][axis] = bounds[0][axis].min(node.uv[axis]);
            bounds[1][axis] = bounds[1][axis].max(node.uv[axis]);
        }
    }
    let even = Even::new(carrier, bounds, periods, chord, dec)?;
    for node in loops.iter_mut().flatten() {
        // The triangulation takes no coordinate this close to zero.
        let [u, v] = even.stretched(node.uv);
        let safe = spade::mitigate_underflow(spade::Point2::new(u, v));
        node.uv = [safe.x, safe.y];
    }
    let bounds = bounds.map(|uv| even.stretched(uv));
    let mut cdt = Cdt::new();
    for boundary in &loops {
        for i in 0..boundary.len() {
            dec.charge_work(1)?;
            let a = insert(&mut cdt, boundary[i])?;
            let b = insert(&mut cdt, boundary[(i + 1) % boundary.len()])?;
            if a == b || !cdt.can_add_constraint(a, b) {
                return if split(&loops, dec)? {
                    Ok(None)
                } else {
                    Err(failure("native preview trim constraints cross or collapse"))
                };
            }
            cdt.add_constraint(a, b);
        }
    }
    seed_rectangles(&even, bounds, &loops, &mut cdt, mesh, options, dec)?;
    finish_face(
        FaceOutput {
            name: region.name,
            same_sense: region.same_sense,
            skip_collapsed: region.skip_collapsed,
            off_carrier_nodes: region.off_carrier_nodes,
            by_crossing: true,
        },
        &even,
        cdt,
        &loops,
        mesh,
        options,
        dec,
    )?;
    covered_once(&borders, start, mesh, dec).map(Some)
}

/// A carrier read with its first parameter stretched, so that a chord of the
/// target's sag is about as long along either parameter. The nearest points in
/// the parameter plane then make triangles that follow the face: across the
/// raw parameters of a cone, radians against millimetres, a triangulation
/// joins points far round the cone from each other, and along a cylinder it
/// would take rows of points that no chord needs. A face that is flat, or
/// bends both ways, keeps its own proportions. The stretch is a power of two,
/// so it rounds nothing.
///
/// Neighbouring cells and triangles ask for the same points, and most
/// triangles outlive a round of refinement, so each point is sampled once and
/// kept.
struct Even<'a, C> {
    carrier: &'a C,
    stretch: f64,
    /// A third of a turn along each axis that turns.
    third: Uv,
    points: RefCell<BTreeMap<[u64; 2], P>>,
}

impl<C: SurfaceSamples> Even<'_, C> {
    fn new<'a>(
        carrier: &'a C,
        [low, high]: [Uv; 2],
        periods: [Option<f64>; 2],
        chord: f64,
        dec: &mut Decider,
    ) -> Result<Even<'a, C>, Refusal> {
        const STEPS: u32 = 16;
        let mut lengths = [0.0; 2];
        let mut bows = [0.0f64; 2];
        for axis in 0..2 {
            for across in [0.25, 0.5, 0.75] {
                let mut row: Vec<P> = Vec::with_capacity(STEPS as usize + 1);
                for step in 0..=STEPS {
                    let mut uv = low;
                    uv[axis] += (high[axis] - low[axis]) * f64::from(step) / f64::from(STEPS);
                    uv[1 - axis] += (high[1 - axis] - low[1 - axis]) * across;
                    row.push(carrier.position(uv, dec)?);
                }
                for pair in row.windows(2) {
                    lengths[axis] += distance(pair[0], pair[1]);
                }
                for three in row.windows(3) {
                    bows[axis] = bows[axis].max(off_chord(three[1], [three[0], three[2]]));
                }
            }
        }
        // Chords an axis takes at the target: the bow of a chord goes with the
        // square of its length, and each of these spans two steps.
        let chords = bows.map(|bow| (f64::from(STEPS) * 0.5 * (2.0 * bow / chord).sqrt()).max(1.0));
        let measures = if (chords[0] > 1.0) == (chords[1] > 1.0) {
            lengths
        } else {
            chords
        };
        let speeds = [0, 1].map(|axis| measures[axis] / (high[axis] - low[axis]));
        let ratio = speeds[0] / speeds[1];
        let stretch = if ratio.is_finite() && ratio > 0.0 {
            // Within a factor of the square root of two of the ratio.
            let (_, exponent) = libm::frexp(ratio * std::f64::consts::SQRT_2);
            libm::ldexp(1.0, (exponent - 1).clamp(-64, 64))
        } else {
            1.0
        };
        let [u, v] = periods.map(|period| period.map_or(f64::INFINITY, |period| period / 3.0));
        Ok(Even {
            carrier,
            stretch,
            third: [u * stretch, v],
            points: RefCell::default(),
        })
    }
    fn stretched(&self, [u, v]: Uv) -> Uv {
        [u * self.stretch, v]
    }
    fn source(&self, [u, v]: Uv) -> Uv {
        [u / self.stretch, v]
    }
}

impl<C: SurfaceSamples> SurfaceSamples for Even<'_, C> {
    const EVEN: bool = true;
    fn reach(&self) -> Uv {
        self.third
    }
    fn position(&self, uv: Uv, dec: &mut Decider) -> Result<P, Refusal> {
        let key = crate::chart::key(uv);
        if let Some(&point) = self.points.borrow().get(&key) {
            return Ok(point);
        }
        let point = self.carrier.position(self.source(uv), dec)?;
        self.points.borrow_mut().insert(key, point);
        Ok(point)
    }
    fn normal(&self, uv: Uv, dec: &mut Decider) -> Result<P, Refusal> {
        self.carrier.normal(self.source(uv), dec)
    }
}

/// Whether a chord follows its curve: the curve's middle lies near the
/// chord's middle, and its quarter points near the chord. A curve that bends
/// both ways can cross its chord at the middle alone.
pub(super) fn follows(ends: [P; 2], middle: P, quarters: [P; 2], target: f64) -> bool {
    let linear = std::array::from_fn(|axis| (ends[0][axis] + ends[1][axis]) * 0.5);
    distance(middle, linear) <= target
        && quarters
            .into_iter()
            .all(|quarter| off_chord(quarter, ends) <= target)
}

#[allow(clippy::too_many_arguments)]
fn cut_to_pole(
    body: &mut PreviewMesh<String, String>,
    rim: Vec<Node>,
    holes: &[Vec<Node>],
    limits: Limits,
    periods: [Option<f64>; 2],
    carrier: &impl SurfaceSamples,
    closure: (bool, Option<(usize, f64)>),
    options: &PreviewOptions,
    dec: &mut Decider,
) -> Result<Vec<Node>, Refusal> {
    let failure = || failure("single periodic rim has no finite collapsed pole");
    let (same_sense, vertex_loop) = closure;
    let [first, last] = [rim[0].uv, rim.last().unwrap().uv];
    let axis = (0..2)
        .find(|&i| periods[i].is_some_and(|p| (last[i] - first[i]).abs() > p * 0.5))
        .ok_or_else(failure)?;
    let period = periods[axis].unwrap();
    let normal = 1 - axis;
    let positive = last[axis] > first[axis];
    let side = usize::from(positive == (same_sense == (axis == 0)));
    let mut uv = first;
    let (pole_v, on_oriented_side) = if let Some(bound) = limits[normal] {
        (bound[side], true)
    } else {
        // STEP cones have an unbounded axial chart. Intersect two sampled
        // meridians, then check that the other meridians meet there too.
        let radial = |h, dec: &mut Decider| -> Result<P, Refusal> {
            let mut a = first;
            a[normal] = h;
            let mut b = a;
            b[axis] += period * 0.5;
            let (a, b) = (carrier.position(a, dec)?, carrier.position(b, dec)?);
            Ok(std::array::from_fn(|i| b[i] - a[i]))
        };
        let h = first[normal];
        let step = h.abs().max(1.0) * if side == 0 { -1.0 } else { 1.0 };
        let a = radial(h, dec)?;
        let b = radial(h + step, dec)?;
        let i = (0..3)
            .max_by(|&i, &j| (b[i] - a[i]).abs().total_cmp(&(b[j] - a[j]).abs()))
            .unwrap();
        let t = a[i] / (a[i] - b[i]);
        if !t.is_finite() || t == 0.0 || (t < 0.0 && vertex_loop.is_none()) {
            return Err(failure());
        }
        (h + t * step, t > 0.0)
    };
    uv[normal] = pole_v;
    let pole = carrier.position(uv, dec)?;
    let rounding = body.positions[rim[0].mesh]
        .iter()
        .chain(&pole)
        .fold(1.0_f64, |scale, x| scale.max(x.abs()))
        * 128.0
        * f64::EPSILON;
    for station in [0.25, 0.5, 0.75] {
        let mut sample = uv;
        sample[axis] += station * period;
        if distance(carrier.position(sample, dec)?, pole) > rounding {
            return Err(failure());
        }
    }
    let chord = options.chord_tolerance.to_f64_nearest();
    let matching = vertex_loop.filter(|&(i, tolerance)| {
        distance(pole, body.positions[i]) <= tolerance.max(rounding).max(chord)
    });
    let mesh = match matching {
        Some((index, _)) => index,
        None if on_oriented_side => push(body, pole, options)?,
        None => return Err(failure()),
    };
    close_rim(rim, holes, axis, pole_v, mesh, carrier, body, options, dec)
}

/// The same seam points one turn along `axis`.
fn turned(nodes: &[Node], axis: usize, turn: f64) -> impl DoubleEndedIterator<Item = Node> + '_ {
    nodes.iter().map(move |node| {
        let mut node = *node;
        node.uv[axis] += turn;
        node
    })
}

/// Closes a winding rim at a pole parameter of the other axis.
///
/// The region runs up the seam from the rim's last station to the pole,
/// back under the rim along the pole line with one node per rim station, all
/// at the pole's one mesh vertex, and down the seam to the rim's first
/// station. Both seam sides are one row of carrier points, and the pole line
/// is split column by column. A side or pole line left as one chord makes
/// the triangulation fan whole rows of stations to its two ends, and on a
/// curved surface such a fan stands up as a fin.
#[allow(clippy::too_many_arguments)]
fn close_rim(
    mut rim: Vec<Node>,
    holes: &[Vec<Node>],
    axis: usize,
    pole: f64,
    mesh: usize,
    carrier: &impl SurfaceSamples,
    body: &mut PreviewMesh<String, String>,
    options: &PreviewOptions,
    dec: &mut Decider,
) -> Result<Vec<Node>, Refusal> {
    let turn = rim[rim.len() - 1].uv[axis] - rim[0].uv[axis];
    // The seam runs up from the first station that meets no trim on the way.
    let to_pole = |from: Uv| {
        let mut top = from;
        top[1 - axis] = pole;
        [from, top]
    };
    dec.charge_traversal(rim.len() as u64)?;
    let clear = (0..rim.len() - 1).find(|&station| {
        let cut = to_pole(rim[station].uv);
        !std::iter::once(rim.as_slice())
            .chain(holes.iter().map(Vec::as_slice))
            .any(|trim| meets(trim, axis, turn.abs(), cut))
    });
    turn_to(&mut rim, clear.unwrap_or(0), axis, turn);
    let [first, last] = [rim[0].uv, rim[rim.len() - 1].uv];
    let side = seam_line(carrier, to_pole(first), body, options, dec)?;
    // A rim may turn back on itself; the pole line runs straight home.
    let under: Vec<Node> = stations(&rim, axis, [last[axis], first[axis]])
        .into_iter()
        .map(|station| {
            let mut uv = first;
            uv[axis] = station;
            uv[1 - axis] = pole;
            Node { uv, mesh }
        })
        .collect();
    rim.extend(turned(&side, axis, turn));
    rim.extend(under);
    rim.extend(side.into_iter().rev());
    Ok(rim)
}

/// A winding boundary that runs out to a pole along its own seam edge and
/// back, opened there.
///
/// Its trim traces both runs at one turn, so the run home does not end where
/// the boundary began. The run home belongs one turn on, and the pole line
/// joins the two.
fn open_at_pole(
    nodes: &[Node],
    periods: [Option<f64>; 2],
    carrier: &impl SurfaceSamples,
    reach: f64,
    dec: &mut Decider,
) -> Result<Option<Vec<Node>>, Refusal> {
    let [first, last] = [nodes[0].uv, nodes[nodes.len() - 1].uv];
    let Some(axis) = (0..2)
        .find(|&i| periods[i].is_some_and(|period| (last[i] - first[i]).abs() > period * 0.5))
    else {
        return Ok(None);
    };
    let Some(tip) = (1..nodes.len() - 1).find(|&i| {
        let [out, home] = [nodes[i - 1], nodes[i + 1]];
        out.mesh == home.mesh && (0..2).all(|i| (out.uv[i] - home.uv[i]).abs() <= 1e-8)
    }) else {
        return Ok(None);
    };
    let turn = last[axis] - first[axis];
    let top = nodes[tip];
    let pole = carrier.position(top.uv, dec)?;
    for quarter in [0.25, 0.5, 0.75] {
        let mut uv = top.uv;
        uv[axis] -= quarter * turn;
        if distance(carrier.position(uv, dec)?, pole) > reach {
            return Ok(None);
        }
    }
    let home = top.uv[axis] - turn;
    let mut ring = nodes[..=tip].to_vec();
    ring.extend(
        stations(nodes, axis, [top.uv[axis], home])
            .into_iter()
            .skip(1)
            .map(|station| {
                let mut node = top;
                node.uv[axis] = station;
                node
            }),
    );
    ring.extend(turned(&nodes[tip + 1..], axis, -turn));
    ring.pop();
    Ok(Some(ring))
}

/// The places along `axis` of a boundary's nodes between two ends, with the
/// ends, in order from the first end to the second.
fn stations(nodes: &[Node], axis: usize, [from, to]: [f64; 2]) -> Vec<f64> {
    let [low, high] = [from.min(to), from.max(to)];
    let mut stations: Vec<f64> = nodes
        .iter()
        .map(|node| node.uv[axis])
        .filter(|station| low < *station && *station < high)
        .chain([low, high])
        .collect();
    stations.sort_unstable_by(f64::total_cmp);
    stations.dedup_by(|a, b| a.to_bits() == b.to_bits());
    if to < from {
        stations.reverse();
    }
    stations
}

/// Whether a refusal is the caller's limit or cancellation rather than this
/// face's geometry.
pub(super) fn control(reason: &Refusal) -> bool {
    matches!(
        reason.code,
        "numbers.deadline"
            | "numbers.operation-budget"
            | "numbers.budget-exhausted"
            | "mesh.preview-resource-limit"
    ) || catallax_numbers::current_operation_work().exhausted
}

/// A position, or `None` where the face's own geometry has none.
pub(super) fn optional<T>(result: Result<T, Refusal>) -> Result<Option<T>, Refusal> {
    match result {
        Ok(value) => Ok(Some(value)),
        Err(reason) if control(&reason) => Err(reason),
        Err(_) => Ok(None),
    }
}

/// Closes a lone winding rim at the vertex its face declares with a
/// VERTEX_LOOP, where sampling alone cannot place the pole.
///
/// The pole is a parameter on the rim's normal axis: a finite chart limit,
/// or where the rim's sampled meridians meet, found by secant steps on the
/// rim's widest diameter. The carrier at that parameter, on four meridians a
/// quarter turn apart, must reach the declared point within its vertex
/// tolerance or the chord target. That point then closes the face.
#[allow(clippy::too_many_arguments)]
fn close_at_vertex(
    body: &mut PreviewMesh<String, String>,
    rim: Vec<Node>,
    holes: &[Vec<Node>],
    periods: [Option<f64>; 2],
    limits: Limits,
    carrier: &impl SurfaceSamples,
    (vertex, tolerance): (usize, f64),
    options: &PreviewOptions,
    dec: &mut Decider,
) -> Result<Vec<Node>, Refusal> {
    let unreached = || failure("single periodic rim does not reach its declared vertex");
    let [first, last] = [rim[0].uv, rim.last().unwrap().uv];
    let axis = (0..2)
        .find(|&i| periods[i].is_some_and(|p| (last[i] - first[i]).abs() > p * 0.5))
        .ok_or_else(unreached)?;
    let period = periods[axis].unwrap();
    let normal = 1 - axis;
    let range = limits[normal];
    let mut candidates: Vec<f64> = range.into_iter().flatten().collect();
    let diameter = |h: f64, dec: &mut Decider| -> Result<Option<P>, Refusal> {
        let mut a = first;
        a[normal] = h;
        let mut b = a;
        b[axis] += period * 0.5;
        let (Some(a), Some(b)) = (
            optional(carrier.position(a, dec))?,
            optional(carrier.position(b, dec))?,
        ) else {
            return Ok(None);
        };
        Ok(Some(std::array::from_fn(|i| b[i] - a[i])))
    };
    let start = first[normal];
    if let Some(across) = diameter(start, dec)? {
        let i = (0..3)
            .max_by(|&i, &j| across[i].abs().total_cmp(&across[j].abs()))
            .unwrap();
        let mut a = (start, across[i]);
        let step = start.abs().max(1.0);
        if let Some(next) = diameter(start + step, dec)? {
            let mut b = (start + step, next[i]);
            for _ in 0..64 {
                dec.charge_work(1)?;
                let next = b.0 - b.1 * (b.0 - a.0) / (b.1 - a.1);
                if !next.is_finite() || next.to_bits() == b.0.to_bits() {
                    break;
                }
                let Some(value) = diameter(next, dec)? else {
                    break;
                };
                a = b;
                b = (next, value[i]);
            }
            if b.0.is_finite() {
                candidates.push(range.map_or(b.0, |[low, high]| b.0.clamp(low, high)));
            }
        }
    }
    let target = body.positions[vertex];
    let reach = tolerance.max(options.chord_tolerance.to_f64_nearest());
    let mut best: Option<(f64, f64)> = None;
    for pole in candidates {
        let mut farthest = 0.0f64;
        for station in 0..4 {
            let mut uv = first;
            uv[normal] = pole;
            uv[axis] += period * f64::from(station) * 0.25;
            let Some(point) = optional(carrier.position(uv, dec))? else {
                farthest = f64::INFINITY;
                break;
            };
            farthest = farthest.max(distance(point, target));
        }
        if farthest <= reach && best.is_none_or(|(_, old)| farthest < old) {
            best = Some((pole, farthest));
        }
    }
    let (pole, _) = best.ok_or_else(unreached)?;
    close_rim(rim, holes, axis, pole, vertex, carrier, body, options, dec)
}

/// Whether a cut meets a trim, on any turn, but at the cut's own ends.
fn meets(trim: &[Node], axis: usize, period: f64, [from, to]: [Uv; 2]) -> bool {
    let orient =
        |a: Uv, b: Uv, c: Uv| (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]);
    let own = |uv: Uv| {
        [from, to]
            .iter()
            .any(|end| end.map(f64::to_bits) == uv.map(f64::to_bits))
    };
    // A rim's last node closes it. A hole's last chord runs to its first node.
    (0..trim.len()).any(|i| {
        let pair = [trim[i], trim[(i + 1) % trim.len()]];
        if pair[0].mesh == pair[1].mesh {
            return false;
        }
        let near = ((from[axis] - pair[0].uv[axis]) / period).round();
        [near - 1.0, near, near + 1.0].into_iter().any(|turn| {
            let [mut a, mut b] = [pair[0].uv, pair[1].uv];
            a[axis] += turn * period;
            b[axis] += turn * period;
            if own(a) || own(b) {
                return false;
            }
            orient(from, to, a) * orient(from, to, b) <= 0.0
                && orient(a, b, from) * orient(a, b, to) <= 0.0
        })
    })
}

/// Brings every boundary onto the turn of the widest one. Each trim starts on
/// a turn of its own, and a hole left a turn away from its face is drawn as a
/// second piece of it.
fn gather(loops: &mut [Vec<Node>], periods: [Option<f64>; 2]) {
    let span = |ring: &[Node], axis: usize| {
        ring.iter().fold([f64::MAX, f64::MIN], |[low, high], node| {
            [low.min(node.uv[axis]), high.max(node.uv[axis])]
        })
    };
    let size = |ring: &[Node]| {
        let [u, v] = [span(ring, 0), span(ring, 1)];
        (u[1] - u[0]) * (v[1] - v[0])
    };
    let Some(outer) = (0..loops.len())
        .max_by(|&a, &b| size(&loops[a]).total_cmp(&size(&loops[b])).then(b.cmp(&a)))
    else {
        return;
    };
    for axis in 0..2 {
        let Some(period) = periods[axis] else {
            continue;
        };
        let middle = |ring: &[Node]| {
            let [low, high] = span(ring, axis);
            (low + high) * 0.5
        };
        let home = middle(&loops[outer]);
        for ring in loops.iter_mut() {
            let turns = ((home - middle(ring)) / period).round();
            if turns != 0.0 {
                for node in ring {
                    node.uv[axis] += turns * period;
                }
            }
        }
    }
}

/// Turns a closed winding rim, whose last station repeats its first one turn
/// on, to start at another of its stations.
fn turn_to(rim: &mut Vec<Node>, station: usize, axis: usize, turn: f64) {
    rim.pop();
    for node in &mut rim[..station] {
        node.uv[axis] += turn;
    }
    rim.rotate_left(station);
    let mut last = rim[0];
    last.uv[axis] += turn;
    rim.push(last);
}

// Cut two noncontractible rims along one common source-parameter seam. The
// additional cut nodes are display samples, not new pickable B-rep edges.
fn cut_band(
    mut rims: Vec<Vec<Node>>,
    holes: &[Vec<Node>],
    carrier: &impl SurfaceSamples,
    mesh: &mut PreviewMesh<String, String>,
    options: &PreviewOptions,
    dec: &mut Decider,
) -> Result<Vec<Node>, Refusal> {
    if rims.len() != 2 {
        return Err(failure(format!(
            "periodic trim has {} winding rims; two must be paired",
            rims.len()
        )));
    }
    let delta = |rim: &[Node]| {
        [
            rim.last().unwrap().uv[0] - rim[0].uv[0],
            rim.last().unwrap().uv[1] - rim[0].uv[1],
        ]
    };
    let first = delta(&rims[0]);
    let axis = usize::from(first[1].abs() > first[0].abs());
    let period = first[axis].abs();
    if !period.is_finite() || period == 0.0 {
        return Err(failure("periodic rim has no finite winding"));
    }
    for rim in &mut rims {
        let winding = delta(rim);
        if (winding[axis].abs() - period).abs() > period * 1e-6
            || winding[1 - axis].abs() > period * 1e-6
        {
            return Err(failure("paired rims have incompatible native winding"));
        }
        if winding[axis] < 0.0 {
            rim.reverse();
        }
    }
    // Cut from the first rim's own station to the second's nearest. A point
    // made on a rim here would be missing from the face across the edge. The
    // first station whose cut meets neither rim on the way is taken: a rim
    // with a notch in it crosses the cuts beside the notch.
    let nearest = |cut: f64| {
        let away = |node: &Node| {
            let delta = (node.uv[axis] - cut) / period;
            (delta - delta.round()).abs()
        };
        let rim = &rims[1];
        (0..rim.len() - 1)
            .min_by(|&a, &b| away(&rim[a]).total_cmp(&away(&rim[b])))
            .unwrap_or(0)
    };
    let mut cut = (0, nearest(rims[0][0].uv[axis]));
    for station in 0..rims[0].len() - 1 {
        let from = rims[0][station].uv;
        let other = nearest(from[axis]);
        let mut to = rims[1][other].uv;
        to[axis] += ((from[axis] - to[axis]) / period).round() * period;
        dec.charge_traversal((rims[0].len() + rims[1].len()) as u64)?;
        if !rims
            .iter()
            .chain(holes)
            .any(|trim| meets(trim, axis, period, [from, to]))
        {
            cut = (station, other);
            break;
        }
    }
    let home = rims[0][cut.0].uv[axis];
    for (rim, split) in rims.iter_mut().zip([cut.0, cut.1]) {
        let shift = ((home - rim[split].uv[axis]) / period).round() * period;
        turn_to(rim, split, axis, period);
        for node in rim.iter_mut() {
            node.uv[axis] += shift;
        }
    }
    let mut first = rims.remove(0);
    let second = rims.remove(0);
    // The seam between the rims is one row of carrier points on both sides
    // of the region, as at a pole (see `close_rim`).
    let side = seam_line(carrier, [second[0].uv, first[0].uv], mesh, options, dec)?;
    first.extend(turned(&side, axis, period).rev());
    first.extend(second.into_iter().rev());
    first.extend(side);
    Ok(first)
}

/// Checks that a drawn face covers the inside of its boundary once.
///
/// Every side of its triangles is shared by two of them that run it opposite
/// ways, or is a chord of the boundary with one triangle on it. The boundary
/// keeps the face on its left, so each of its chords is run the same way by
/// that triangle: with a hole on the wrong side, some would be run backwards.
/// Where all of them are, the source's sense flag contradicts its boundary, and
/// the answer is true. See [`face_alike`].
fn covered_once(
    borders: &[Vec<usize>],
    start: usize,
    mesh: &PreviewMesh<String, String>,
    dec: &mut Decider,
) -> Result<bool, Refusal> {
    dec.charge_traversal((mesh.triangles.len() - start) as u64)?;
    // How often a side is run from its lower point to its higher one, and back.
    let mut sides = BTreeMap::<[usize; 2], [i32; 2]>::new();
    for triangle in &mesh.triangles[start..] {
        for i in 0..3 {
            let [a, b] = [triangle.vertices[i], triangle.vertices[(i + 1) % 3]];
            sides.entry([a.min(b), a.max(b)]).or_default()[usize::from(a > b)] += 1;
        }
    }
    // A chord the boundary runs both ways is a seam: the face is on both
    // sides of it.
    let mut chords = BTreeMap::<[usize; 2], [i32; 2]>::new();
    for border in borders {
        for pair in border.windows(2).filter(|pair| pair[0] != pair[1]) {
            let [a, b] = [pair[0], pair[1]];
            chords.entry([a.min(b), a.max(b)]).or_default()[usize::from(a > b)] += 1;
        }
    }
    let uncovered = |side: &[usize; 2], run: &[i32; 2]| {
        failure(format!(
            "the face's triangles do not cover it once: the side from {:?} to {:?} has {} on one hand and {} on the other",
            mesh.positions[side[0]], mesh.positions[side[1]], run[0], run[1]
        ))
    };
    let (mut along, mut against) = (false, false);
    for (side, run) in &sides {
        match chords.remove(side).unwrap_or_default() {
            [a, b] if a == b => {
                if run[0] != run[1] || run[0] != 1 {
                    return Err(uncovered(side, run));
                }
            }
            chord if chord == *run => along = true,
            [a, b] if [b, a] == *run => against = true,
            _ => return Err(uncovered(side, run)),
        }
    }
    if let Some((side, _)) = chords.iter().find(|(_, [a, b])| a != b) {
        return Err(uncovered(side, &[0; 2]));
    }
    if along && against {
        return Err(failure("the face lies on both sides of its boundary"));
    }
    Ok(against)
}

/// Turns the faces whose sense flag contradicts their boundary, if they are
/// the fewer. Neighbours are joined by their boundaries, so a face drawn
/// against its own faces the other way than they do. Where most faces are
/// drawn against theirs, it is the rest that face the other way.
pub(super) fn face_alike(mesh: &mut PreviewMesh<String, String>, against: &[bool]) {
    let fewer = against.iter().filter(|against| **against).count() * 2 <= against.len();
    for (face, against) in mesh.faces.iter().zip(against) {
        if *against == fewer {
            let triangles = &mut mesh.triangles[face.triangles.clone()];
            for triangle in triangles.iter_mut() {
                let [a, b, c] = triangle.vertices;
                triangle.vertices = [a, c, b];
            }
            triangles.sort_unstable_by_key(|triangle| triangle.vertices);
        }
    }
}

/// The chart limits of a face whose every boundary is a hole, on a surface that
/// closes on itself: a ball with pockets in it. The outline is cut open where
/// no hole lies. `None` where some boundary goes round the face, the surface
/// has an open end, or the holes leave no such place.
fn around_holes(
    loops: &[Vec<Node>],
    same_sense: bool,
    periods: [Option<f64>; 2],
    limits: Limits,
) -> Option<[[f64; 2]; 2]> {
    let hole = |ring: &Vec<Node>| {
        let doubled: f64 = (0..ring.len())
            .map(|i| {
                let [a, b] = [ring[i].uv, ring[(i + 1) % ring.len()].uv];
                let from = ring[0].uv;
                (a[0] - from[0]) * (b[1] - from[1]) - (b[0] - from[0]) * (a[1] - from[1])
            })
            .sum();
        (doubled < 0.0) == same_sense
    };
    if !loops.iter().all(hole) {
        return None;
    }
    let mut bounds = [[0.0; 2]; 2];
    for axis in 0..2 {
        bounds[axis] = match (periods[axis], limits[axis]) {
            (Some(period), _) => {
                let start = free_place(loops, axis, period)?;
                [start, start + period]
            }
            // A limit beside a turning axis is a pole.
            (None, Some(range)) if periods[1 - axis].is_some() => range,
            _ => return None,
        };
    }
    Some(bounds)
}

/// The middle of the widest stretch of a turning axis that no boundary covers.
fn free_place(loops: &[Vec<Node>], axis: usize, period: f64) -> Option<f64> {
    let mut covered: Vec<[f64; 2]> = loops
        .iter()
        .map(|ring| {
            let [low, high] = ring.iter().fold([f64::MAX, f64::MIN], |[low, high], node| {
                [low.min(node.uv[axis]), high.max(node.uv[axis])]
            });
            let shift = low.div_euclid(period) * period;
            [low - shift, high - shift]
        })
        .collect();
    covered.sort_unstable_by(|a, b| a[0].total_cmp(&b[0]));
    // Walk one turn from the first boundary's end back to its start.
    let [start, mut reach] = covered[0];
    for [_, high] in &covered {
        reach = reach.max(high - period);
    }
    let mut widest = (0.0, None);
    for [low, high] in covered[1..].iter().copied().chain([[start + period; 2]]) {
        if low - reach > widest.0 {
            widest = (low - reach, Some((low + reach) * 0.5));
        }
        reach = reach.max(high);
    }
    widest.1
}

/// The outline of a face with no boundary of its own, cut open along its
/// chart's limits. Two limits that are one curve in space share its points,
/// and a limit that is one point in space is drawn as that point.
fn domain_loop(
    carrier: &impl SurfaceSamples,
    [[left, right], [low, high]]: [[f64; 2]; 2],
    mesh: &mut PreviewMesh<String, String>,
    options: &PreviewOptions,
    dec: &mut Decider,
) -> Result<Vec<Node>, Refusal> {
    // Stations of each side, corner to corner, with their points in space.
    let side = |from: Uv, to: Uv, dec: &mut Decider| {
        let mut places = vec![from];
        places.extend(seam_places(carrier, [from, to], options, dec)?);
        places.push(to);
        places
            .into_iter()
            .map(|uv| Ok((uv, carrier.position(uv, dec)?)))
            .collect::<Result<Vec<(Uv, P)>, Refusal>>()
    };
    let middle = [(left + right) * 0.5, (low + high) * 0.5];
    let across = side([left, middle[1]], [right, middle[1]], dec)?;
    let along = side([middle[0], low], [middle[0], high], dec)?;
    let mut sides = [
        side([left, low], [right, low], dec)?,
        side([left, high], [right, high], dec)?,
        side([left, low], [left, high], dec)?,
        side([right, low], [right, high], dec)?,
    ];
    let size = sides
        .iter()
        .flatten()
        .flat_map(|(_, point)| point)
        .fold(1.0f64, |size, value| size.max(value.abs()));
    let near = |a: P, b: P| distance(a, b) <= size * 1e-9;
    let collapsed = sides
        .each_ref()
        .map(|side| side.iter().all(|(_, point)| near(*point, side[0].1)));
    for (i, side) in sides.iter_mut().enumerate() {
        // The line at a pole is split as the face's middle line is, so no one
        // triangle spans the whole turn there.
        if collapsed[i] {
            let point = side[0].1;
            let axis = usize::from(i >= 2);
            let fixed = side[0].0[1 - axis];
            *side = [&across, &along][axis]
                .iter()
                .map(|(uv, _)| {
                    let mut uv = *uv;
                    uv[1 - axis] = fixed;
                    (uv, point)
                })
                .collect();
        }
    }
    // Points already made, so that sides and corners that meet share them.
    let mut made: Vec<(P, usize)> = Vec::new();
    let mut rows = Vec::new();
    for (i, side) in sides.iter().enumerate() {
        let twin = (i % 2 == 1
            && side.len() == sides[i - 1].len()
            && side
                .iter()
                .zip(&sides[i - 1])
                .all(|((_, a), (_, b))| near(*a, *b)))
        .then(|| i - 1);
        let mut row: Vec<Node> = Vec::with_capacity(side.len());
        for (j, &(uv, point)) in side.iter().enumerate() {
            let corner = j == 0 || j + 1 == side.len();
            let known = if let Some(twin) = twin {
                let row: &Vec<Node> = &rows[twin];
                Some(row[j].mesh)
            } else if collapsed[i] && j > 0 {
                Some(row[0].mesh)
            } else if corner {
                made.iter()
                    .find(|(other, _)| near(*other, point))
                    .map(|(_, index)| *index)
            } else {
                None
            };
            let index = match known {
                Some(index) => index,
                None => push(mesh, point, options)?,
            };
            if corner {
                made.push((point, index));
            }
            row.push(Node { uv, mesh: index });
        }
        rows.push(row);
    }
    let [bottom, top, left, right] = <[Vec<Node>; 4]>::try_from(rows)
        .map_err(|_| failure("a natural outline has four sides"))?;
    let open = |row: Vec<Node>| {
        let count = row.len() - 1;
        row.into_iter().take(count)
    };
    let back = |mut row: Vec<Node>| {
        row.reverse();
        row
    };
    Ok(open(bottom)
        .chain(open(right))
        .chain(open(back(top)))
        .chain(open(back(left)))
        .collect())
}

/// The places strictly between two parameter points of one seam line, as many
/// as the chord target asks for.
fn seam_places(
    carrier: &impl SurfaceSamples,
    [from, to]: [Uv; 2],
    options: &PreviewOptions,
    dec: &mut Decider,
) -> Result<Vec<Uv>, Refusal> {
    let at = |t: f64| -> Uv { std::array::from_fn(|i| from[i] + (to[i] - from[i]) * t) };
    let target = options.chord_tolerance.to_f64_nearest() * 0.125;
    let mut places = Vec::new();
    let points = [
        carrier.position(from, dec)?,
        carrier.position(at(0.5), dec)?,
        carrier.position(to, dec)?,
    ];
    let mut stack = vec![(0.0, 1.0, points, 0)];
    while let Some((a, b, [first, actual, last], depth)) = stack.pop() {
        dec.charge_work(1)?;
        let mid = (a + b) * 0.5;
        let quarters = [
            carrier.position(at((a + mid) * 0.5), dec)?,
            carrier.position(at((mid + b) * 0.5), dec)?,
        ];
        if follows([first, last], actual, quarters, target) {
            if b < 1.0 {
                places.push(at(b));
            }
        } else if depth == 24 {
            return Err(failure("seam subdivision reached its sampling limit"));
        } else {
            stack.push((mid, b, [actual, quarters[1], last], depth + 1));
            stack.push((a, mid, [first, quarters[0], actual], depth + 1));
        }
    }
    Ok(places)
}

/// [`seam_places`] with a new mesh point at each.
fn seam_line(
    carrier: &impl SurfaceSamples,
    ends: [Uv; 2],
    body: &mut PreviewMesh<String, String>,
    options: &PreviewOptions,
    dec: &mut Decider,
) -> Result<Vec<Node>, Refusal> {
    seam_places(carrier, ends, options, dec)?
        .into_iter()
        .map(|uv| {
            Ok(Node {
                uv,
                mesh: push(body, carrier.position(uv, dec)?, options)?,
            })
        })
        .collect()
}
