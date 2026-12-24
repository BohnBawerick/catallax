//! One face of an approximate part, drawn from its boundary on its carrier:
//! seams and poles opened, holes brought to the face's turn, the inside
//! triangulated within the chord target and checked to be covered once.
use std::collections::BTreeMap;

use catallax_numbers::{Decider, Refusal};
use spade::Triangulation;

use super::imported::{
    Cdt, FaceOutput, Node, SurfaceSamples, finish_face, insert, inside, off_chord, push,
    seed_rectangles,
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
    /// from a node back to the same mesh point.
    pub boundaries: Vec<Vec<Node>>,
    /// The point a VERTEX_LOOP closes the face at, and its tolerance.
    pub vertex: Option<(usize, f64)>,
    /// The chart limits that bound a face with no boundary.
    pub natural: Option<[[f64; 2]; 2]>,
    pub periods: [Option<f64>; 2],
    pub limits: Limits,
    /// Whether the nodes may lie off the carrier. See [`FaceOutput`].
    pub off_carrier_nodes: bool,
    pub skip_collapsed: bool,
    /// How far the triangles may miss the carrier, in millimetres.
    pub target: f64,
    /// Whether to take the sense flag as wrong where it alone tells the face
    /// from the rest of its surface. See [`misread`].
    pub misread: bool,
}

/// How a face came out.
#[derive(Clone, Copy)]
pub(super) struct Drawn {
    /// Its sense flag contradicts its boundary. See [`face_alike`].
    pub against: bool,
    /// Its boundary cuts a closed surface in two, and the sense flag alone
    /// told which part is the face.
    pub by_flag: bool,
}

/// Whether a chord between two parameter points bends off its own line in
/// space by more than the face's triangles may miss it.
pub(super) fn bends(
    carrier: &impl SurfaceSamples,
    [from, to]: [Uv; 2],
    periods: [Option<f64>; 2],
    target: f64,
    dec: &mut Decider,
) -> Result<bool, Refusal> {
    let middle = |a: Uv, b: Uv| std::array::from_fn(|i| (a[i] + b[i]) * 0.5);
    let ends = [carrier.position(from, dec)?, carrier.position(to, dec)?];
    let strays =
        |at: Uv, dec: &mut Decider| Ok(off_chord(carrier.position(at, dec)?, ends) > target);
    if !strays(middle(from, to), dec)? {
        return Ok(false);
    }
    // A pole's own longitude says nothing. The chord leaves it along the
    // meridian of its other end.
    for (axis, period) in periods.into_iter().enumerate() {
        let Some(period) = period else { continue };
        for [mut pole, other] in [[from, to], [to, from]] {
            if collapses(carrier, pole, (axis, period), target, dec)? {
                pole[axis] = other[axis];
                return strays(middle(pole, other), dec);
            }
        }
    }
    Ok(true)
}

/// Whether a chart's turning axis has no length at a place: a pole, whatever
/// longitude is written for it.
fn collapses(
    carrier: &impl SurfaceSamples,
    uv: Uv,
    (axis, period): (usize, f64),
    target: f64,
    dec: &mut Decider,
) -> Result<bool, Refusal> {
    let mut opposite = uv;
    opposite[axis] += period * 0.5;
    let across = distance(carrier.position(uv, dec)?, carrier.position(opposite, dec)?);
    Ok(across <= target)
}

/// Runs a boundary along the line a chart draws for a pole, wherever it passes
/// one, and says whether the sense flag chose the way.
///
/// A boundary that reaches a pole on one meridian and leaves it on another
/// runs along that line in between, the way that keeps the face on its left.
/// The nearest turn of the second meridian does not say which way that is,
/// least of all for the edges of half a ball, half a turn apart either way.
/// Where the surface has a pole at one end alone, only one way closes the
/// boundary, whatever the flag. A way that leaves the boundary winding round
/// a surface with two poles makes the face the part round the other pole.
fn through_poles(
    nodes: &mut Vec<Node>,
    sense: bool,
    (periods, limits): ([Option<f64>; 2], Limits),
    on: (&impl SurfaceSamples, f64),
    options: &PreviewOptions,
    dec: &mut Decider,
) -> Result<bool, Refusal> {
    for (axis, period) in periods.into_iter().enumerate() {
        let Some(period) = period else { continue };
        let axis = (axis, period);
        if let Some(round) = through_poles_along(nodes, sense, axis, limits, on, options, dec)? {
            return Ok(round);
        }
    }
    Ok(false)
}

/// [`through_poles`] for the poles where one turning axis has no length, or
/// `None` where the boundary passes none it can be run along.
fn through_poles_along(
    nodes: &mut Vec<Node>,
    sense: bool,
    (axis, period): (usize, f64),
    limits: Limits,
    (carrier, target): (&impl SurfaceSamples, f64),
    options: &PreviewOptions,
    dec: &mut Decider,
) -> Result<Option<bool>, Refusal> {
    let across = 1 - axis;
    dec.charge_traversal(nodes.len() as u64)?;
    // A pole can come as one node or as several, from an edge with no length.
    let mut stops = nodes.clone();
    stops.dedup_by_key(|node| node.mesh);
    let count = stops.len() - 1;
    if count < 2 {
        return Ok(None);
    }
    // How far the boundary turns at each node on a pole, from the node before
    // to the one after.
    let mut turns = BTreeMap::<usize, f64>::new();
    let way = |high: bool| {
        if high == (sense == (axis == 0)) {
            -1.0
        } else {
            1.0
        }
    };
    let turn = |from: Node, to: Node, way: f64| {
        let turn = ((to.uv[axis] - from.uv[axis]) * way).rem_euclid(period);
        // Out and back along one meridian is a whole turn.
        let whole = turn <= period * 1e-6 || turn >= period * (1.0 - 1e-6);
        way * if whole { period } else { turn }
    };
    for i in 0..count {
        let [before, at, after] = [stops[(i + count - 1) % count], stops[i], stops[i + 1]];
        let rise = [before, after].map(|node| at.uv[across] - node.uv[across]);
        if rise[0] * rise[1] > 0.0 && collapses(carrier, at.uv, (axis, period), target, dec)? {
            turns.insert(i, turn(before, after, way(rise[0] > 0.0)));
        }
    }
    let run = |i: usize| stops[i + 1].uv[axis] - stops[i].uv[axis];
    let turned_at = |i: usize| turns.contains_key(&(i % count));
    let repeated = nodes.windows(2).filter(|pair| pair[0].mesh == pair[1].mesh);
    let at_pole = |mesh: usize| turns.keys().any(|&i| stops[i].mesh == mesh);
    if turns.is_empty() || !repeated.map(|pair| pair[0].mesh).all(at_pole) {
        return Ok(None);
    }
    let mut round = false;
    if let Some(ends) = limits[across] {
        round = true;
        for end in ends {
            let mut uv = stops[0].uv;
            uv[across] = end;
            round = round && collapses(carrier, uv, (axis, period), target, dec)?;
        }
    }
    // How far the boundary has gone round when it is back at its start.
    let straight: f64 = (0..count)
        .filter(|&i| !turned_at(i) && !turned_at(i + 1))
        .map(run)
        .sum();
    let net = |other: bool| {
        turns.values().fold(straight, |net, turn| {
            net + turn - if other { period.copysign(*turn) } else { 0.0 }
        })
    };
    let near = |net: f64, turns: f64| (net.abs() - turns * period).abs() <= period * 1e-3;
    let other = if near(net(false), 0.0) || (round && near(net(false), 1.0)) {
        false
    } else if near(net(true), 0.0) {
        true
    } else {
        return Ok(None);
    };
    let turn = |turn: f64| turn - if other { period.copysign(turn) } else { 0.0 };
    let first = (0..count)
        .find(|&i| !turned_at(i))
        .ok_or_else(|| failure("a boundary lies in one point of its face"))?;
    let mut ring = vec![stops[first]];
    let mut uv = stops[first].uv;
    for i in (0..count).map(|step| (first + step) % count) {
        let node = stops[i + 1];
        uv[across] = node.uv[across];
        if let Some(&along) = turns.get(&((i + 1) % count)) {
            let end = farthest(&stops, across, uv[across]);
            let turn = [0.0, turn(along)];
            for station in pole_stations(uv, end, (axis, turn), carrier, options, dec)? {
                uv[axis] = station;
                ring.push(Node { uv, ..node });
            }
            continue;
        } else if !turned_at(i) {
            uv[axis] += run(i);
        }
        ring.push(Node { uv, ..node });
    }
    *nodes = ring;
    Ok(Some(round))
}

/// Draws a face. Where its boundary's chords cross in the chart, `split` is
/// given them, and says whether it asked for a finer boundary: the face is
/// then left undrawn, for the pass that has one.
pub(super) fn draw(
    region: Region<'_>,
    carrier: &impl SurfaceSamples,
    mut split: impl FnMut(&[Vec<Node>], &mut Decider) -> Result<bool, Refusal>,
    mesh: &mut PreviewMesh<String, String>,
    options: &PreviewOptions,
    dec: &mut Decider,
) -> Result<Option<Drawn>, Refusal> {
    let start = mesh.triangles.len();
    let chord = options.chord_tolerance.to_f64_nearest();
    let periods = region.periods;
    let borders: Vec<Vec<usize>> = region
        .boundaries
        .iter()
        .map(|nodes| nodes.iter().map(|node| node.mesh).collect())
        .collect();
    let mut loops: Vec<Vec<Node>> = Vec::new();
    let mut winding: Vec<Vec<Node>> = Vec::new();
    let sense = region.same_sense != region.misread;
    let mut by_flag = false;
    for mut nodes in region.boundaries {
        let charts = (periods, region.limits);
        by_flag |= through_poles(
            &mut nodes,
            sense,
            charts,
            (carrier, region.target),
            options,
            dec,
        )?;
        let [first, last] = [nodes[0], nodes[nodes.len() - 1]];
        let winds = periods.into_iter().enumerate().any(|(axis, period)| {
            period.is_some_and(|period| {
                let delta = last.uv[axis] - first.uv[axis];
                let turns = (delta / period).round();
                turns.abs() >= 1.0 && (delta - turns * period).abs() <= period * 1e-6
            })
        });
        if winds {
            winding.push(nodes);
        } else {
            nodes.pop();
            loops.push(nodes);
        }
    }
    if let Some(bounds) = region.natural {
        loops.push(domain_loop(carrier, bounds, mesh, options, dec)?);
    } else if winding.is_empty() && !loops.is_empty() {
        let charts = (periods, region.limits);
        winding = around_holes(
            &mut loops,
            sense,
            charts,
            (carrier, region.target),
            mesh,
            options,
            dec,
        )?;
        by_flag |= !winding.is_empty();
    } else if let [rim] = winding.as_slice() {
        let closed = cut_to_pole(
            mesh,
            rim,
            (periods, region.limits),
            carrier,
            (sense, region.vertex),
            options,
            dec,
        );
        let line = match (closed, region.vertex) {
            (Err(reason), Some(vertex)) if !control(&reason) => close_at_vertex(
                mesh,
                rim,
                (periods, region.limits),
                carrier,
                vertex,
                options,
                dec,
            )?,
            (closed, _) => closed?,
        };
        winding.push(line);
    }
    if !winding.is_empty() {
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
    let mut rings = Vec::with_capacity(loops.len());
    for boundary in &loops {
        dec.charge_traversal(boundary.len() as u64)?;
        // Every other point of those left, from far apart to neighbours. One
        // after the next round a fine circle, each new point would lie outside
        // all the ones before it and be joined to them all over again.
        let mut points = vec![None; boundary.len()];
        let mut stride = boundary.len().next_power_of_two();
        points[0] = Some(insert(&mut cdt, boundary[0])?);
        while stride > 1 {
            for i in (stride / 2..boundary.len()).step_by(stride) {
                points[i] = Some(insert(&mut cdt, boundary[i])?);
            }
            stride /= 2;
        }
        rings.push(points);
    }
    for points in rings {
        dec.charge_traversal(points.len() as u64)?;
        for i in 0..points.len() {
            let ends = points[i].zip(points[(i + 1) % points.len()]);
            let joined = ends.is_some_and(|(a, b)| {
                a != b && cdt.can_add_constraint(a, b) && {
                    cdt.add_constraint(a, b);
                    // A chord through another point comes out in two pieces.
                    cdt.get_edge_from_neighbors(a, b).is_some()
                }
            });
            if !joined {
                return if split(&loops, dec)? {
                    Ok(None)
                } else {
                    Err(failure("native preview trim constraints cross or collapse"))
                };
            }
        }
    }
    let cells = (options, region.target);
    seed_rectangles(&even, bounds, &loops, &mut cdt, mesh, cells, dec)?;
    finish_face(
        FaceOutput {
            name: region.name,
            same_sense: region.same_sense,
            skip_collapsed: region.skip_collapsed,
            off_carrier_nodes: region.off_carrier_nodes,
            by_crossing: true,
            target: region.target,
        },
        &even,
        cdt,
        &loops,
        mesh,
        options,
        dec,
    )?;
    let against = covered_once(&borders, start, mesh, dec)?;
    Ok(Some(Drawn { against, by_flag }))
}

/// A carrier read with its first parameter stretched, so that a chord of the
/// target's sag is about as long along either parameter. The nearest points in
/// the parameter plane then make triangles that follow the face: across the
/// raw parameters of a cone, radians against millimetres, a triangulation
/// joins points far round the cone from each other, and along a cylinder it
/// would take rows of points that no chord needs. A face that is flat keeps its
/// own proportions. The stretch is a power of two,
/// so it rounds nothing.
struct Even<'a, C> {
    carrier: &'a C,
    stretch: f64,
    /// A third of a turn along each axis that turns.
    third: Uv,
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
        let measures = if chords[0].max(chords[1]) <= 1.0 {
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
        self.carrier.position(self.source(uv), dec)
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

/// The pole that closes a lone winding rim, as the line the chart draws for it.
fn cut_to_pole(
    body: &mut PreviewMesh<String, String>,
    rim: &[Node],
    (periods, limits): ([Option<f64>; 2], Limits),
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
    let node = Node { uv, mesh };
    pole_line(
        node,
        farthest(rim, normal, pole_v),
        (axis, period),
        carrier,
        options,
        dec,
    )
}

/// The same seam points one turn along `axis`.
fn turned(nodes: &[Node], axis: usize, turn: f64) -> impl DoubleEndedIterator<Item = Node> + '_ {
    nodes.iter().map(move |node| {
        let mut node = *node;
        node.uv[axis] += turn;
        node
    })
}

/// The line a chart draws for a pole, once round, as a rim whose every node is
/// the pole's one point.
///
/// It is split as the parallel halfway to the face's other end is: left as one
/// chord, it would have whole rows of stations joined to its two ends, and on
/// a curved surface such a fan stands up as a fin.
fn pole_line(
    pole: Node,
    end: f64,
    (axis, period): (usize, f64),
    carrier: &impl SurfaceSamples,
    options: &PreviewOptions,
    dec: &mut Decider,
) -> Result<Vec<Node>, Refusal> {
    let turn = [0.0, period];
    let along = pole_stations(pole.uv, end, (axis, turn), carrier, options, dec)?;
    Ok(along
        .into_iter()
        .map(|station| {
            let mut node = pole;
            node.uv[axis] = station;
            node
        })
        .collect())
}

/// Where to split a pole's line between two turns of its own longitude, with
/// the ends. See [`pole_line`].
fn pole_stations(
    pole: Uv,
    end: f64,
    (axis, turn): (usize, [f64; 2]),
    carrier: &impl SurfaceSamples,
    options: &PreviewOptions,
    dec: &mut Decider,
) -> Result<Vec<f64>, Refusal> {
    let halfway = turn.map(|turn| {
        let mut uv = pole;
        uv[axis] += turn;
        uv[1 - axis] = (pole[1 - axis] + end) * 0.5;
        uv
    });
    let places = seam_places(carrier, halfway, options, dec)?;
    let between = places.into_iter().map(|place| place[axis]);
    Ok(std::iter::once(halfway[0][axis])
        .chain(between)
        .chain([halfway[1][axis]])
        .collect())
}

/// The boundary's place farthest from another along one axis.
fn farthest(nodes: &[Node], axis: usize, from: f64) -> f64 {
    nodes
        .iter()
        .map(|node| node.uv[axis])
        .max_by(|a, b| (a - from).abs().total_cmp(&(b - from).abs()))
        .unwrap_or(from)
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
fn close_at_vertex(
    body: &PreviewMesh<String, String>,
    rim: &[Node],
    (periods, limits): ([Option<f64>; 2], Limits),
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
    let mut uv = first;
    uv[normal] = pole;
    let node = Node { uv, mesh: vertex };
    pole_line(
        node,
        farthest(rim, normal, pole),
        (axis, period),
        carrier,
        options,
        dec,
    )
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

/// Brings every hole onto the turn where it lies inside the widest boundary.
/// Each trim starts on a turn of its own, and a hole left a turn away from its
/// face is drawn as a second piece of it.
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
    let middle = |ring: &[Node]| [0, 1].map(|axis| span(ring, axis).iter().sum::<f64>() * 0.5);
    let home = middle(&loops[outer]);
    let (before, rest) = loops.split_at_mut(outer);
    let [outer, after @ ..] = rest else {
        return;
    };
    for ring in before.iter_mut().chain(after) {
        // The turns nearest the middle first. A slanted cut can leave the hole
        // on the one beside it.
        let at = middle(ring);
        let near: Uv = std::array::from_fn(|axis| {
            periods[axis].map_or(0.0, |period| ((home[axis] - at[axis]) / period).round())
        });
        let shifted = |[u, v]: [f64; 2]| -> Uv {
            let turns = [near[0] + u, near[1] + v];
            std::array::from_fn(|axis| periods[axis].map_or(0.0, |period| turns[axis] * period))
        };
        let beside = [0.0, -1.0, 1.0];
        let shift = beside
            .into_iter()
            .flat_map(|v| beside.map(|u| shifted([u, v])))
            .find(|shift| {
                let uv = std::array::from_fn(|axis| ring[0].uv[axis] + shift[axis]);
                inside(uv, std::slice::from_ref(outer))
            })
            .unwrap_or_else(|| shifted([0.0; 2]));
        for node in ring {
            node.uv = std::array::from_fn(|axis| node.uv[axis] + shift[axis]);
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

/// Cuts the band between two winding rims open, from a station of the one to a
/// station of the other: a point made on a rim here would be missing from the
/// face across the edge. A pole is a rim too, all in one point. The points
/// made along the cut are display samples, not new pickable B-rep edges.
fn cut_band(
    rims: Vec<Vec<Node>>,
    holes: &[Vec<Node>],
    carrier: &impl SurfaceSamples,
    mesh: &mut PreviewMesh<String, String>,
    options: &PreviewOptions,
    dec: &mut Decider,
) -> Result<Vec<Node>, Refusal> {
    let mut rims = <[Vec<Node>; 2]>::try_from(rims).map_err(|rims| {
        failure(format!(
            "periodic trim has {} winding rims; two must be paired",
            rims.len()
        ))
    })?;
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
    let height = |rim: &[Node]| {
        rim.windows(2)
            .map(|pair| {
                let across = pair[0].uv[1 - axis] + pair[1].uv[1 - axis];
                (pair[1].uv[axis] - pair[0].uv[axis]) * across
            })
            .sum::<f64>()
    };
    if height(&rims[0]) > height(&rims[1]) {
        rims.swap(0, 1);
    }
    let cut = way_across(&rims, holes, (axis, period), dec)?;
    let [mut low, mut high] = rims;
    turn_to(&mut low, cut.stations[0], axis, period);
    turn_to(&mut high, cut.stations[1], axis, period);
    for node in &mut high {
        node.uv[axis] += cut.turns * period;
    }
    // The seam between the rims is one row of carrier points on both sides
    // of the region.
    let mut side = Vec::new();
    let places: Vec<Uv> = std::iter::once(low[0].uv)
        .chain(cut.places)
        .chain([high[0].uv])
        .rev()
        .collect();
    for (i, pair) in places.windows(2).enumerate() {
        side.extend(seam_line(carrier, [pair[0], pair[1]], mesh, options, dec)?);
        if i + 2 < places.len() {
            side.push(Node {
                uv: pair[1],
                mesh: push(mesh, carrier.position(pair[1], dec)?, options)?,
            });
        }
    }
    low.extend(turned(&side, axis, period).rev());
    low.extend(high.into_iter().rev());
    low.extend(side);
    Ok(low)
}

/// Where a band is cut open.
struct Cut {
    /// The stations of its low rim and its high one that the cut joins.
    stations: [usize; 2],
    /// How many turns on the high rim's station lies.
    turns: f64,
    /// Where the cut bends in between.
    places: Vec<Uv>,
}

/// A rim's or a hole's node, in the chart unrolled over three turns.
#[derive(Clone, Copy)]
struct Stop {
    at: Uv,
    /// The station and the turn of a node of the high rim.
    high: Option<(usize, f64)>,
}
impl spade::HasPosition for Stop {
    type Scalar = f64;
    fn position(&self) -> spade::Point2<f64> {
        spade::mitigate_underflow(spade::Point2::new(self.at[0], self.at[1]))
    }
}

/// Finds a way between a band's rims that meets no boundary on any turn.
///
/// Where the straight line from the low rim's first station is not clear, the
/// band and its holes are triangulated, unrolled over the turns on either
/// side, and a walk from triangle to triangle that crosses no boundary chord
/// leads from rim to rim. A band in one piece always has one, however its
/// holes lie. The walk is then pulled straight where that stays clear.
fn way_across(
    [low, high]: &[Vec<Node>; 2],
    holes: &[Vec<Node>],
    (axis, period): (usize, f64),
    dec: &mut Decider,
) -> Result<Cut, Refusal> {
    let trims = || {
        [low, high]
            .into_iter()
            .map(Vec::as_slice)
            .chain(holes.iter().map(Vec::as_slice))
    };
    let count = trims().map(<[Node]>::len).sum::<usize>() as u64;
    let clear = |ends: [Uv; 2]| !trims().any(|trim| meets(trim, axis, period, ends));
    let from = low[0].uv;
    let away = |node: &Node| {
        let delta = (node.uv[axis] - from[axis]) / period;
        (delta - delta.round()).abs()
    };
    dec.charge_traversal(count)?;
    let nearest = (0..high.len() - 1)
        .min_by(|&a, &b| away(&high[a]).total_cmp(&away(&high[b])))
        .unwrap_or(0);
    let turns = ((from[axis] - high[nearest].uv[axis]) / period).round();
    let on = |station: usize, turns: f64| {
        let mut uv = high[station].uv;
        uv[axis] += turns * period;
        uv
    };
    let straight = Cut {
        stations: [0, nearest],
        turns,
        places: Vec::new(),
    };
    if clear([from, on(nearest, turns)]) {
        return Ok(straight);
    }
    // One turn along by the band's height across, as a square.
    let heights = || trims().flatten().map(|node| node.uv[1 - axis]);
    let bottom = heights().fold(f64::INFINITY, f64::min);
    let top = heights().fold(f64::NEG_INFINITY, f64::max);
    let unroll = |uv: Uv| [uv[axis] / period, (uv[1 - axis] - bottom) / (top - bottom)];
    let roll = |at: Uv| {
        let mut uv = [0.0; 2];
        uv[axis] = at[0] * period;
        uv[1 - axis] = bottom + at[1] * (top - bottom);
        uv
    };
    dec.charge_traversal(count * 3)?;
    let mut cdt = spade::ConstrainedDelaunayTriangulation::<Stop>::new();
    let mut chords = Vec::new();
    let mut starts = Vec::new();
    for (index, trim) in trims().enumerate() {
        // A rim's last node is its first, one turn on.
        let rim = index < 2;
        // Each trim starts on a turn of its own. The high rim runs from beside
        // the low one's start, and a hole lies along it.
        let along = if rim { 0.0 } else { period * 0.5 };
        let home = ((from[axis] + along - trim[0].uv[axis]) / period).round();
        let nodes = &trim[..trim.len() - usize::from(rim)];
        let mut before = None;
        for turn in [-1.0, 0.0, 1.0] {
            let mut handles = Vec::with_capacity(nodes.len());
            for (station, node) in nodes.iter().enumerate() {
                let mut uv = node.uv;
                uv[axis] += (home + turn) * period;
                let stop = Stop {
                    at: unroll(uv),
                    high: (index == 1).then_some((station, home + turn)),
                };
                let handle = cdt
                    .insert(stop)
                    .map_err(|error| failure(format!("unrolled trim: {error}")))?;
                handles.push(handle);
            }
            chords.extend(handles.windows(2).map(|pair| [pair[0], pair[1]]));
            let ends = [handles[0], handles[handles.len() - 1]];
            if rim {
                chords.extend(before.map(|last| [last, ends[0]]));
                before = Some(ends[1]);
            } else {
                chords.push([ends[1], ends[0]]);
            }
            if index == 0 && turn == 0.0 {
                starts = handles;
            }
        }
    }
    for [a, b] in chords {
        if a == b {
            continue;
        }
        if !cdt.can_add_constraint(a, b) {
            // Chords that cross are for the drawing to find, which asks for a
            // finer boundary.
            return Ok(straight);
        }
        cdt.add_constraint(a, b);
    }
    // How the walk came to each triangle: from which one, and through which
    // place on the side between them; or from which station.
    let mut came = vec![None; cdt.num_all_faces()];
    let mut queue = std::collections::VecDeque::new();
    for (station, pair) in starts.windows(2).enumerate() {
        let chord = cdt.get_edge_from_neighbors(pair[0], pair[1]);
        if let Some(face) = chord.and_then(|chord| chord.face().as_inner())
            && came[face.index()].is_none()
        {
            came[face.index()] = Some((None, station, [0.0; 2]));
            queue.push_back(face.fix());
        }
    }
    dec.charge_traversal(cdt.num_all_faces() as u64)?;
    while let Some(at) = queue.pop_front() {
        let face = cdt.face(at);
        let (_, station, _) = came[at.index()].unwrap_or((None, 0, [0.0; 2]));
        if let Some((end, turns)) = face.vertices().iter().find_map(|stop| stop.data().high) {
            let mut places = vec![on(end, turns)];
            let mut step = came[at.index()];
            while let Some((Some(before), _, place)) = step {
                places.push(roll(place));
                step = came[before];
            }
            places.push(low[station].uv);
            places.reverse();
            let mut pulled = vec![places[0]];
            let mut i = 0;
            while i + 1 < places.len() {
                dec.charge_traversal(count)?;
                i = (i + 2..places.len())
                    .rev()
                    .find(|&j| clear([places[i], places[j]]))
                    .unwrap_or(i + 1);
                pulled.push(places[i]);
            }
            pulled.pop();
            return Ok(Cut {
                stations: [station, end],
                turns,
                places: pulled.split_off(1),
            });
        }
        for side in face.adjacent_edges() {
            if !side.is_constraint_edge()
                && let Some(next) = side.rev().face().as_inner()
                && came[next.index()].is_none()
            {
                let [a, b] = [side.from().data().at, side.to().data().at];
                let place = std::array::from_fn(|i| (a[i] + b[i]) * 0.5);
                came[next.index()] = Some((Some(at.index()), station, place));
                queue.push_back(next.fix());
            }
        }
    }
    Err(failure("the face's boundaries part it in two"))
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
    // Every run of a side, by its ends and its direction: first by triangles,
    // then by the boundary. A chord the boundary runs both ways is a seam: the
    // face is on both sides of it.
    let run = |[a, b]: [usize; 2], chord: bool| {
        let back = usize::from(a > b);
        ([a.min(b), a.max(b)], back + if chord { 2 } else { 0 })
    };
    let mut runs: Vec<_> = mesh.triangles[start..]
        .iter()
        .flat_map(|triangle| {
            let [a, b, c] = triangle.vertices;
            [[a, b], [b, c], [c, a]]
        })
        .map(|side| run(side, false))
        .collect();
    let chords = borders.iter().flat_map(|border| border.windows(2));
    let chords = chords.filter(|pair| pair[0] != pair[1]);
    runs.extend(chords.map(|pair| run([pair[0], pair[1]], true)));
    runs.sort_unstable();
    let (mut along, mut against) = (false, false);
    for side in runs.chunk_by(|a, b| a.0 == b.0) {
        let mut counts = [0; 4];
        for (_, kind) in side {
            counts[*kind] += 1;
        }
        let [there, back, chord, chord_back] = counts;
        if chord == chord_back && there == back && there <= 1 {
            continue;
        }
        if chord != chord_back && [there, back] == [chord, chord_back] {
            along = true;
        } else if chord != chord_back && [there, back] == [chord_back, chord] {
            against = true;
        } else {
            let ends = side[0].0.map(|end| mesh.positions[end]);
            return Err(failure(format!(
                "the face's triangles do not cover it once: the side from {:?} to {:?} has {there} on one hand and {back} on the other",
                ends[0], ends[1]
            )));
        }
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
pub(super) fn face_alike(mesh: &mut PreviewMesh<String, String>, drawn: &[Drawn]) {
    let fewer = drawn.iter().filter(|face| face.against).count() * 2 <= drawn.len();
    for (face, drawn) in mesh.faces.iter().zip(drawn) {
        if drawn.against == fewer {
            let triangles = &mut mesh.triangles[face.triangles.clone()];
            for triangle in triangles.iter_mut() {
                let [a, b, c] = triangle.vertices;
                triangle.vertices = [a, c, b];
            }
            triangles.sort_unstable_by_key(|triangle| triangle.vertices);
        }
    }
}

/// Whether a shell shows that the sense flags its faces were told apart by are
/// wrong, from its drawn faces as [`face_alike`] left them.
///
/// A cap of a ball with the wrong flag has the boundary of the rest of the
/// ball with the right one, so the face alone cannot tell. Its shell can: most
/// of the other faces contradict their own flags, or the closed shell comes
/// out with its inside outside. `flipped` faces were already read without
/// their flags.
pub(super) fn misread(
    mesh: &PreviewMesh<String, String>,
    faces: &[(usize, Drawn)],
    (void, flipped): (bool, bool),
    dec: &mut Decider,
) -> Result<bool, Refusal> {
    if !faces.iter().any(|(_, drawn)| drawn.by_flag) {
        return Ok(false);
    }
    let plain = faces.iter().filter(|(_, drawn)| !drawn.by_flag);
    let against = plain.clone().filter(|(_, drawn)| drawn.against).count();
    if against * 2 > plain.count() {
        return Ok(!flipped);
    }
    let mut sides = BTreeMap::<[usize; 2], i32>::new();
    let mut volume = 0.0;
    for (face, _) in faces {
        let triangles = &mesh.triangles[mesh.faces[*face].triangles.clone()];
        dec.charge_traversal(triangles.len() as u64)?;
        for triangle in triangles {
            let home = mesh.positions[triangle.vertices[0]];
            let base = mesh.positions[mesh.triangles[0].vertices[0]];
            let from =
                |at: P, to: usize| -> P { std::array::from_fn(|i| mesh.positions[to][i] - at[i]) };
            let [u, v] = [1, 2].map(|i| from(home, triangle.vertices[i]));
            let out = from(base, triangle.vertices[0]);
            volume += (0..3)
                .map(|i| {
                    let [j, k] = [(i + 1) % 3, (i + 2) % 3];
                    out[i] * (u[j] * v[k] - u[k] * v[j])
                })
                .sum::<f64>();
            for i in 0..3 {
                let [a, b] = [triangle.vertices[i], triangle.vertices[(i + 1) % 3]];
                *sides.entry([a.min(b), a.max(b)]).or_default() += if a < b { 1 } else { -1 };
            }
        }
    }
    let closed = sides.values().all(|run| *run == 0);
    Ok(closed && if void { volume > 0.0 } else { volume < 0.0 })
}

/// The two rims that close a face whose every boundary is a hole, on a surface
/// that closes on itself: the poles of a ball with pockets in it, or one line
/// round a ring, seen from both sides. None where some boundary goes round the
/// face or the surface has an open end.
fn around_holes(
    loops: &mut [Vec<Node>],
    sense: bool,
    (periods, limits): ([Option<f64>; 2], Limits),
    (carrier, target): (&impl SurfaceSamples, f64),
    mesh: &mut PreviewMesh<String, String>,
    options: &PreviewOptions,
    dec: &mut Decider,
) -> Result<Vec<Vec<Node>>, Refusal> {
    let hole = |ring: &Vec<Node>| {
        let doubled: f64 = (0..ring.len())
            .map(|i| {
                let [a, b] = [ring[i].uv, ring[(i + 1) % ring.len()].uv];
                let from = ring[0].uv;
                (a[0] - from[0]) * (b[1] - from[1]) - (b[0] - from[0]) * (a[1] - from[1])
            })
            .sum();
        (doubled < 0.0) == sense
    };
    if !loops.iter().all(hole) {
        return Ok(Vec::new());
    }
    let mut uv = loops[0][0].uv;
    let mut rims = Vec::new();
    let (axis, period) = match periods {
        [Some(period), None] => (0, period),
        [None, Some(period)] => (1, period),
        [None, None] => return Ok(rims),
        [Some(first), Some(second)] => {
            // A line along either axis opens the ring into a band.
            let Some((axis, start)) = [(0, second), (1, first)]
                .into_iter()
                .find_map(|(axis, over)| Some((axis, free_place(loops, 1 - axis, over)?)))
            else {
                return Err(failure("the face's holes leave no line round its ring"));
            };
            let [period, over] = if axis == 0 {
                [first, second]
            } else {
                [second, first]
            };
            for ring in loops {
                let low = ring
                    .iter()
                    .map(|node| node.uv[1 - axis])
                    .fold(f64::MAX, f64::min);
                let turns = ((low - start) / over).floor();
                for node in ring {
                    node.uv[1 - axis] -= turns * over;
                }
            }
            uv[1 - axis] = start;
            let mut end = uv;
            end[axis] += period;
            let first = Node {
                uv,
                mesh: push(mesh, carrier.position(uv, dec)?, options)?,
            };
            let mut line = vec![first];
            line.extend(seam_line(carrier, [uv, end], mesh, options, dec)?);
            line.push(Node { uv: end, ..first });
            rims.push(turned(&line, 1 - axis, over).collect());
            rims.push(line);
            return Ok(rims);
        }
    };
    // Where the axis across ends in anything but two poles, the face has an
    // edge there, and its boundaries are no holes.
    let Some(ends) = limits[1 - axis] else {
        return Ok(rims);
    };
    for end in ends {
        uv[1 - axis] = end;
        if !collapses(carrier, uv, (axis, period), target, dec)? {
            return Ok(rims);
        }
    }
    for (end, other) in [(ends[0], ends[1]), (ends[1], ends[0])] {
        uv[1 - axis] = end;
        let pole = Node {
            uv,
            mesh: push(mesh, carrier.position(uv, dec)?, options)?,
        };
        rims.push(pole_line(
            pole,
            other,
            (axis, period),
            carrier,
            options,
            dec,
        )?);
    }
    Ok(rims)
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

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::TAU;

    /// A ring's tube, or a straight one where the ring has no radius.
    struct Tube {
        ring: f64,
        radius: f64,
    }
    impl SurfaceSamples for Tube {
        fn position(&self, [u, v]: Uv, _: &mut Decider) -> Result<P, Refusal> {
            let [ring, radius] = [self.ring, self.radius];
            Ok(if ring > 0.0 {
                let out = ring + radius * v.cos();
                [out * u.cos(), out * u.sin(), radius * v.sin()]
            } else {
                [radius * u.cos(), radius * u.sin(), v]
            })
        }
        fn normal(&self, _: Uv, _: &mut Decider) -> Result<P, Refusal> {
            unreachable!("no angle is asked for")
        }
    }

    /// Two staggered rows of round holes that leave no straight line from one
    /// end of a tube to the other, nor round a ring's tube between them.
    #[test]
    fn a_tube_opens_between_holes_that_block_every_straight_cut() {
        for ring in [0.0, 12.0] {
            let carrier = Tube { ring, radius: 4.0 };
            let options = PreviewOptions::default();
            let dec = &mut Decider::default();
            let mut mesh = PreviewMesh::default();
            let mut boundaries = Vec::new();
            let mut rim = |at: &dyn Fn(f64) -> Uv, closed: bool, dec: &mut Decider| {
                let mut nodes: Vec<Node> = (0..256)
                    .map(|i| {
                        let uv = at(TAU * f64::from(i) / 256.0);
                        let point = carrier.position(uv, dec).unwrap();
                        let mesh = push(&mut mesh, point, &options).unwrap();
                        Node { uv, mesh }
                    })
                    .collect();
                let first = nodes[0];
                let uv = if closed { first.uv } else { at(TAU) };
                nodes.push(Node { uv, ..first });
                nodes
            };
            let mut removed = 0.0;
            for row in 0..2 {
                for i in 0..5 {
                    let centre = [
                        TAU * (f64::from(i) + 0.5 * f64::from(row)) / 5.0,
                        if row == 0 { 1.0 } else { 2.4 },
                    ];
                    // Clockwise, with the face on its left. Each a turn away
                    // from the last.
                    let reach = 0.4;
                    let hole = |t: f64| {
                        [
                            centre[0] + reach * t.cos() + TAU * f64::from(i - 2),
                            centre[1] - reach * t.sin(),
                        ]
                    };
                    boundaries.push(rim(&hole, true, dec));
                    for j in 0..100 {
                        let r = reach * (f64::from(j) + 0.5) / 100.0;
                        for k in 0..100 {
                            let v = centre[1] + r * (TAU * f64::from(k) / 100.0).sin();
                            let out = if ring > 0.0 {
                                4.0 * (ring + 4.0 * v.cos())
                            } else {
                                4.0
                            };
                            removed += out * r * (reach / 100.0) * (TAU / 100.0);
                        }
                    }
                }
            }
            let whole = if ring > 0.0 {
                TAU * TAU * ring * 4.0
            } else {
                boundaries.push(rim(&|t| [t, 0.0], false, dec));
                boundaries.push(rim(&|t| [7.0 * TAU - t, 4.0], false, dec));
                TAU * 4.0 * 4.0
            };
            let region = Region {
                name: "tube",
                same_sense: true,
                boundaries,
                vertex: None,
                natural: None,
                periods: [Some(TAU), (ring > 0.0).then_some(TAU)],
                limits: [None; 2],
                off_carrier_nodes: true,
                skip_collapsed: false,
                target: 0.01,
                misread: false,
            };
            let drawn = draw(region, &carrier, |_, _| Ok(false), &mut mesh, &options, dec);
            assert!(!drawn.unwrap().unwrap().against);
            let area: f64 = mesh
                .triangles
                .iter()
                .map(|triangle| {
                    let [a, b, c] = triangle.vertices.map(|i| mesh.positions[i]);
                    let [u, v]: [P; 2] = [b, c].map(|p| std::array::from_fn(|i| p[i] - a[i]));
                    let part = |i: usize, j: usize| u[i] * v[j] - u[j] * v[i];
                    part(0, 1).hypot(part(1, 2)).hypot(part(2, 0)) * 0.5
                })
                .sum();
            let expected = whole - removed;
            assert!(
                (area - expected).abs() < expected * 0.005,
                "ring {ring}: {area} of {expected}"
            );
        }
    }
}
