//! One face of an approximate part, drawn from its boundary on its carrier:
//! seams and poles opened, holes brought to the face's turn, the inside
//! triangulated within the chord target and checked to be covered once.
use std::collections::HashSet;
use std::ops::Range;

use catallax_numbers::{Decider, Refusal};
use spade::Triangulation;

use super::{
    breaks::Bridged,
    chart::SAME_MM,
    crease::Crease,
    cut::{Cut, way_across, way_round},
    imported::{
        Cdt, FaceOutput, Node, SurfaceSamples, bound, cross, dot, finish_face, insert, norm,
        off_chord, push, seed_rectangles,
    },
    sides::Shared,
    turning::{
        Chord, Closure, Corner, Corners, Frame, Part, Rim, Turning, mean_height, turn_above,
    },
    untie::untie,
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
pub(super) struct Region<'a, F> {
    pub name: &'a F,
    pub same_sense: bool,
    /// Each boundary in its own direction, which keeps the face on its left,
    /// from a node back to the same mesh point.
    pub boundaries: Vec<Vec<Node>>,
    /// The point a VERTEX_LOOP closes the face at, and its tolerance.
    pub vertex: Option<(usize, f64)>,
    /// The chart limits that bound a face with no boundary.
    pub natural: Option<[[f64; 2]; 2]>,
    pub closure: Closure,
    pub corners: &'a Corners,
}

/// How a face came out.
#[derive(Clone, Debug)]
pub(super) struct Drawn {
    /// Its sense flag contradicts the way its boundary runs. Its triangles
    /// follow the boundary.
    pub against: bool,
    /// Its boundary leaves a finite part of its surface on either side, so the
    /// sense flag alone told which is the face. See [`super::shell`].
    pub choice: bool,
    /// The sides of its triangles along its boundary, as they run.
    pub border: Vec<[usize; 2]>,
}

/// Where a chord bends off its own line in space.
#[derive(Clone, Copy, Debug)]
pub(super) enum Bend {
    /// Somewhere along a smooth stretch of the surface.
    Smooth,
    /// At a corner of the surface: a place along an axis.
    Corner(usize, f64),
}

/// Whether a chord between two parameter points bends off its own line in space by
/// more than the face's triangles may miss it, and where.
///
/// It is judged where an edge's own chords are, see [`follows`], as a chord that
/// bends both ways can cross its line in the middle. Between two corners of the
/// surface it bends smoothly, and at one it can turn: it is judged there too.
///
/// Its ends can be corners of the face.
///
/// A chord bends as well where the parameters run unevenly along it, although it stays
/// on its line: see [`slides`].
pub(super) fn bends<C: SurfaceSamples>(
    surface: &Turning<'_, C>,
    (chord, corners): ([Uv; 2], [Option<Corner>; 2]),
    target: f64,
    dec: &mut Decider,
) -> Result<Option<Bend>, Refusal> {
    // A point of the face beside the chord is on the wrong side of it by as much as the
    // chord bends, and a triangle that far over is folded. Between its places a cubic
    // can bend a tenth more than at them, and the edge is drawn to an eighth of the
    // target. Within three quarters, all of it stays within the whole.
    let target = target * 0.75;
    let carrier = surface.carrier;
    let ends = [
        carrier.position(chord[0], dec)?,
        carrier.position(chord[1], dec)?,
    ];
    let periods = surface.closure.periods;
    let strays = |[from, to]: [Uv; 2], dec: &mut Decider| -> Result<Option<Bend>, Refusal> {
        let mut furthest = (target, None);
        let mut slides_at = (target, Bend::Smooth);
        for axis in 0..2 {
            let onto = [from[axis].min(to[axis]), from[axis].max(to[axis])];
            for place in carrier.corners(axis) {
                for turn in turns_over([place; 2], onto, periods[axis]) {
                    let place = place + by_turns([turn; 2], periods)[axis];
                    let part = (place - from[axis]) / (to[axis] - from[axis]);
                    if !(part > 0.0 && part < 1.0) {
                        continue;
                    }
                    let mut at = between([from, to], part);
                    at[axis] = place;
                    let at = carrier.position(at, dec)?;
                    let off = off_chord(at, ends);
                    if off > furthest.0 {
                        furthest = (off, Some(Bend::Corner(axis, place)));
                    }
                    let slid = slide(at, ends, part);
                    if slid > slides_at.0 {
                        slides_at = (slid, Bend::Corner(axis, place));
                    }
                }
            }
        }
        if furthest.1.is_some() {
            return Ok(furthest.1);
        }
        let mut slid = 0.0f64;
        for part in [0.5, 0.25, 0.75, OUT_OF_STEP] {
            let at = carrier.position(between([from, to], part), dec)?;
            if off_chord(at, ends) > target {
                return Ok(Some(Bend::Smooth));
            }
            slid = slid.max(slide(at, ends, part));
        }
        // The middle of a stretch slides by no more than its ends and itself together.
        let uneven = 2.0 * slid > target && slides(carrier, [from, to], ends, target, dec)?;
        Ok(uneven.then_some(slides_at.1))
    };
    let found = strays(chord, dec)?;
    if found.is_none() {
        return Ok(None);
    }
    // A pole's own longitude says nothing. The chord leaves it along the
    // meridian of its other end.
    let [from, to] = chord;
    for (end, [mut pole, other]) in [[from, to], [to, from]].into_iter().enumerate() {
        if let Some(axis) = surface.at_pole([pole, other], corners[end], dec)? {
            pole[axis] = other[axis];
            return strays(
                if end == 0 {
                    [pole, other]
                } else {
                    [other, pole]
                },
                dec,
            );
        }
    }
    Ok(found)
}

/// How far a place of a chord slides along it: how far from its own part of the way it
/// is in space.
fn slide(at: P, [from, to]: [P; 2], part: f64) -> f64 {
    let way: P = std::array::from_fn(|i| to[i] - from[i]);
    let long = norm(way);
    let own: P = std::array::from_fn(|i| at[i] - from[i]);
    if long > 0.0 {
        (dot(own, way) / long - part * long).abs()
    } else {
        0.0
    }
}

/// Whether the parameters run so unevenly along a chord that some stretch of it has its
/// middle elsewhere in space than in the chart, by a part of its length.
///
/// The inside of a face is measured halfway along the sides of its triangles, and a
/// side that slides by a quarter of its length is no measure of the surface: see
/// [`super::imported`]. Sides beside a chord slide as it does, and no point inside the
/// face mends that. Points would be asked for nearer and nearer to the chord. The way
/// out is to split the chord itself (Ruppert, "A Delaunay refinement algorithm for
/// quality 2-dimensional mesh generation", 1995). Between two knots the parameters run
/// as a polynomial does, so stretches down to a quarter tell, and the halves of a split
/// chord are asked in turn.
fn slides<C: SurfaceSamples>(
    carrier: &C,
    chord: [Uv; 2],
    [from, to]: [P; 2],
    target: f64,
    dec: &mut Decider,
) -> Result<bool, Refusal> {
    const PARTS: u32 = 8;
    /// Half of what a side may slide by.
    const SLIDE: f64 = 0.125;
    let way: P = std::array::from_fn(|i| to[i] - from[i]);
    let long = norm(way);
    let mut along = Vec::with_capacity(PARTS as usize + 1);
    for part in 0..=PARTS {
        let at = between(chord, f64::from(part) / f64::from(PARTS));
        let at = carrier.position(at, dec)?;
        let own: P = std::array::from_fn(|i| at[i] - from[i]);
        along.push(dot(own, way) / long);
    }
    Ok((1..=PARTS as usize / 2).any(|half| {
        along.windows(2 * half + 1).any(|stretch| {
            let [first, middle, last] = [stretch[0], stretch[half], stretch[2 * half]];
            let slid = (middle - 0.5 * (first + last)).abs();
            slid > target && slid > SLIDE * (last - first).abs()
        })
    }))
}

fn between([from, to]: [Uv; 2], part: f64) -> Uv {
    std::array::from_fn(|i| from[i] + (to[i] - from[i]) * part)
}

/// Where an edge lies in a chart, by its own parameter and a place nearby. `None`
/// where it is not found there.
pub(super) type Placing<'a> = dyn FnMut(f64, Uv, &mut Decider) -> Result<Option<Uv>, Refusal> + 'a;

/// Where an edge needs points of its own for its chords to stay by it on a surface, by
/// its own parameter. A chord is halved until none of its parts bends, and at a corner
/// of the surface it gets the edge's own point there, so that no part goes over it.
///
/// All are found at once. The passes of a drawing are few, and how many halvings a
/// chord takes hangs on how unevenly the parameters run: where they stand still at an
/// end, each halving only halves what the chord is off.
///
/// A point at one place with an end of its chord is none to add. An edge that crosses a
/// part of the surface where the chart runs on and space does not, comes to both corners
/// of that part at once.
pub(super) fn straightened<C: SurfaceSamples>(
    surface: &Turning<'_, C>,
    chord: &Chord,
    target: f64,
    place: &mut Placing<'_>,
    dec: &mut Decider,
) -> Result<Vec<f64>, Refusal> {
    /// Halvings of a chord at the most.
    const DEEP: u32 = 32;
    let periods = surface.closure.periods;
    // On the turn that the chord is on.
    let mut placed = |at: f64, near: Uv, dec: &mut Decider| -> Result<Option<Uv>, Refusal> {
        Ok(place(at, near, dec)?.map(|mut uv| {
            for (axis, period) in periods.iter().enumerate() {
                if let Some(period) = *period {
                    uv[axis] += ((near[axis] - uv[axis]) / period).round() * period;
                }
            }
            uv
        }))
    };
    let mut found = Vec::new();
    let mut stack = vec![(chord.range, chord.uv, chord.corners, 0)];
    while let Some(([a, b], ends, corners, depth)) = stack.pop() {
        let bend = bends(surface, (ends, corners), target, dec)?;
        let lines = breaks_off(surface, ends);
        let carrier = surface.carrier;
        let places = [
            carrier.position(ends[0], dec)?,
            carrier.position(ends[1], dec)?,
        ];
        // A piece over a line where the surface breaks off is off it however short.
        if !lines.is_empty() && distance(places[0], places[1]) <= target {
            continue;
        }
        let mut line = None;
        for (axis, place) in lines {
            if line.is_none() && !on_line(carrier, (ends, places), (axis, place), dec)? {
                line = Some(Bend::Corner(axis, place));
            }
        }
        // The edge needs a point on such a line however straight it runs.
        let Some(bend) = bend.or(line) else {
            continue;
        };
        dec.charge_work(1)?;
        let middle = a + (b - a) * 0.5;
        let own = match bend {
            Bend::Corner(axis, corner) => {
                let goal = (axis, corner);
                corner_of([a, b], ends, goal, &mut placed, dec)?
            }
            Bend::Smooth => None,
        };
        let apart = |uv: Uv, dec: &mut Decider| -> Result<bool, Refusal> {
            let at = carrier.position(uv, dec)?;
            Ok(places.iter().all(|end| distance(*end, at) > SAME_MM))
        };
        let own = match own {
            Some((at, uv)) if apart(uv, dec)? => Some((at, uv)),
            _ => None,
        };
        let (at, uv) = match own {
            Some((at, uv)) => (at, Some(uv)),
            None => (middle, placed(middle, between(ends, 0.5), dec)?),
        };
        if depth == DEEP || !(a.min(b) < at && at < a.max(b)) {
            continue;
        }
        if own.is_none()
            && let Some(uv) = uv
            && !apart(uv, dec)?
        {
            continue;
        }
        found.push(at);
        if let Some(uv) = uv {
            stack.push(([a, at], [ends[0], uv], [corners[0], None], depth + 1));
            stack.push(([at, b], [uv, ends[1]], [None, corners[1]], depth + 1));
        }
    }
    Ok(found)
}

/// The lines that a chord comes to where the surface can break off: for each its axis, and
/// its place along it on the turn that the chord is on.
fn breaks_off<C: SurfaceSamples>(
    surface: &Turning<'_, C>,
    [from, to]: [Uv; 2],
) -> Vec<(usize, f64)> {
    let periods = surface.closure.periods;
    let mut lines = Vec::new();
    for axis in 0..2 {
        let onto = [from[axis].min(to[axis]), from[axis].max(to[axis])];
        for place in surface.carrier.breaks(axis) {
            let turned = turns_over([place; 2], onto, periods[axis])
                .map(|turn| place + by_turns([turn; 2], periods)[axis]);
            let over = turned.filter(|place| (onto[0]..=onto[1]).contains(place));
            lines.extend(over.map(|place| (axis, place)));
        }
    }
    lines
}

/// Whether either end of a chord is on a line where the surface can break off, as the side
/// that the end is on goes up to it.
fn on_line<C: SurfaceSamples>(
    carrier: &C,
    (ends, places): ([Uv; 2], [P; 2]),
    (axis, line): (usize, f64),
    dec: &mut Decider,
) -> Result<bool, Refusal> {
    let beside = (ends[1][axis] - ends[0][axis]).abs() * libm::ldexp(1.0, -30);
    for (end, place) in ends.into_iter().zip(places) {
        let mut at = end;
        at[axis] = line + beside.copysign(end[axis] - line);
        if distance(carrier.position(at, dec)?, place) <= SAME_MM {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Where an edge comes to a place along one axis of a chart between two of its points
/// on either side, by the secant that keeps the root between its ends (the Illinois
/// rule; Dowell and Jarratt, 1971). `None` where the edge is not found on the way.
fn corner_of(
    [mut a, mut b]: [f64; 2],
    [mut from, mut to]: [Uv; 2],
    (axis, corner): (usize, f64),
    placed: &mut Placing<'_>,
    dec: &mut Decider,
) -> Result<Option<(f64, Uv)>, Refusal> {
    const STEPS: usize = 64;
    // Far nearer than a place that is taken to be on the corner: see [`Even::on_crease`].
    let near = (to[axis] - from[axis]).abs() * libm::ldexp(1.0, -36);
    let mut off = [from[axis] - corner, to[axis] - corner];
    let mut last = None;
    // Which end moved last.
    let mut moved = None;
    for _ in 0..STEPS {
        dec.charge_work(1)?;
        let part = off[0] / (off[0] - off[1]);
        let at = a + (b - a) * part;
        if !(a.min(b) < at && at < a.max(b)) {
            break;
        }
        let Some(uv) = placed(at, between([from, to], part), dec)? else {
            return Ok(None);
        };
        last = Some((at, uv));
        let miss = uv[axis] - corner;
        if miss.abs() <= near {
            break;
        }
        let end = usize::from((miss > 0.0) == (off[1] > 0.0));
        if end == 1 {
            (b, to) = (at, uv);
        } else {
            (a, from) = (at, uv);
        }
        off[end] = miss;
        // The other end counts half where it stays a second time.
        if moved.replace(end) == Some(end) {
            off[1 - end] *= 0.5;
        }
    }
    Ok(last)
}

/// A face's outline in the chart, opened along its poles and seams, with its
/// holes on the turn where they lie inside it; the sense its triangles have in
/// the chart; and whether the surface has another part for the face.
type Outline = (Vec<Vec<Node>>, bool, bool);

/// Reads a face's outline, or finds the chords where its boundary crosses itself.
fn outline<C: SurfaceSamples, F, E>(
    region: &Region<'_, F>,
    surface: &Turning<'_, C>,
    sense: bool,
    mesh: &mut PreviewMesh<F, E>,
    options: &PreviewOptions,
    dec: &mut Decider,
) -> Result<Result<Outline, Vec<[Node; 2]>>, Refusal> {
    let vertex = region
        .vertex
        .map(|(at, tolerance)| (mesh.positions[at], tolerance));
    // A point on the boundary, as closely as that is drawn, does not say on
    // which side of it the face is.
    let chord = options.chord_tolerance.to_f64_nearest();
    let on_boundary = |at: P| {
        region.boundaries.iter().any(|nodes| {
            nodes.windows(2).any(|pair| {
                let ends = [pair[0].mesh, pair[1].mesh].map(|mesh_at| mesh.positions[mesh_at]);
                off_chord(at, ends) <= chord
            })
        })
    };
    let vertex = vertex.filter(|(at, _)| !on_boundary(*at));
    let turns = region.closure.periods.iter().any(Option::is_some);
    let uncut = uncut(&region.boundaries, region.closure.periods);
    let boundaries = uncut.as_ref().unwrap_or(&region.boundaries);
    let boundaries = surface.close(boundaries, region.corners, dec)?;
    let read = |sense: bool, dec: &mut Decider| {
        surface.read(&boundaries, sense, (vertex, region.corners), options, dec)
    };
    let told = read(sense, dec)?;
    // Only where the surface closes on itself is there another part, and then
    // the one boundary of a patch always has it on its other side.
    let choice = match &told {
        Some(reading) if turns && surface.closed(dec)? => {
            let patch = matches!(reading.part, Part::Inside) && boundaries.len() == 1;
            patch || read(!sense, dec)?.is_some()
        }
        _ => false,
    };
    let other = if told.is_none() && turns {
        read(!sense, dec)?
    } else {
        None
    };
    let (reading, sense) = match (told, other) {
        (Some(reading), _) => (reading, sense),
        (None, Some(reading)) => (reading, !sense),
        (None, None) => {
            return Err(failure(
                "the face's boundaries leave no finite part of its turning surface in one piece",
            ));
        }
    };
    let mut boundaries = reading.boundaries;
    let over = overruns(&boundaries, region.closure.periods, dec)?;
    if !over.is_empty() {
        return Ok(Err(over));
    }
    let mut rims = Vec::new();
    let frame = match reading.part {
        Part::Inside => {
            for ring in &mut boundaries {
                ring.pop();
            }
            gather(&mut boundaries, region.closure.periods, dec)?;
            return Ok(Ok((boundaries, sense, choice)));
        }
        Part::Band { frame, low, high } => {
            for (rim, other) in [(low, high), (high, low)] {
                rims.push(match rim {
                    Rim::Boundary(i) => {
                        let mut rim = boundaries[i].clone();
                        if frame.to(rim[rim.len() - 1].uv)[0] < frame.to(rim[0].uv)[0] {
                            rim.reverse();
                        }
                        rim
                    }
                    Rim::Pole(at, point) => {
                        let end = match other {
                            Rim::Pole(end, _) => end,
                            Rim::Boundary(i) => mean_height(&boundaries[i], &frame),
                        };
                        let near = |&(vertex, tolerance): &(usize, f64)| {
                            surface.names((mesh.positions[vertex], tolerance), point)
                        };
                        let index = match region.vertex.filter(near) {
                            Some((vertex, _)) => vertex,
                            None => push(mesh, point, options)?,
                        };
                        pole_line(index, [at, end], &frame, surface.carrier, options, dec)?
                    }
                });
            }
            let ends = [low, high];
            let own = |i: usize| {
                ends.iter()
                    .any(|rim| matches!(rim, Rim::Boundary(j) if *j == i))
            };
            let mut index = 0;
            boundaries.retain(|_| {
                index += 1;
                !own(index - 1)
            });
            frame
        }
        Part::Ring => {
            let frame = Frame::along([1, 0], region.closure.periods)
                .ok_or_else(|| failure("a ring has no turns"))?;
            let (places, round) = way_round(&boundaries, sense, &frame, dec)?;
            let line = Frame::along(round, region.closure.periods)
                .ok_or_else(|| failure("the way round a ring is no single turn"))?;
            let places: Vec<Uv> = places.into_iter().map(|at| frame.back(at)).collect();
            let mut low: Vec<Node> = Vec::new();
            for pair in places.windows(2) {
                low.push(Node {
                    uv: pair[0],
                    mesh: push(mesh, surface.carrier.position(pair[0], dec)?, options)?,
                });
                low.extend(seam_line(
                    surface.carrier,
                    [pair[0], pair[1]],
                    mesh,
                    options,
                    dec,
                )?);
            }
            low.push(Node {
                uv: places[places.len() - 1],
                ..low[0]
            });
            let high = moved(&low, line.shift([0, 1])).collect();
            rims.extend([low, high]);
            line
        }
    };
    let [low, high] =
        <[Vec<Node>; 2]>::try_from(rims).map_err(|_| failure("a band has two rims"))?;
    let ring = open_band(
        [low, high],
        &boundaries,
        &frame,
        surface,
        mesh,
        options,
        dec,
    )?;
    let mut loops = vec![ring];
    for mut hole in boundaries {
        hole.pop();
        loops.push(hole);
    }
    gather(&mut loops, region.closure.periods, dec)?;
    Ok(Ok((loops, sense, choice)))
}

/// A face's boundaries without its cuts, where more than one of them has any.
///
/// A cut runs out along edges and straight back, and bounds nothing: the face is on both
/// sides of it. One from a rim to a pole tells where the face goes round the pole. Where a
/// hole lies over such a cut, the rim and the hole each have a part of it, both may come
/// to the pole, and a part between them can be a boundary of its own. The face goes round
/// the pole once all the same, and what bounds it is what is left without them.
fn uncut(boundaries: &[Vec<Node>], periods: [Option<f64>; 2]) -> Option<Vec<Vec<Node>>> {
    let mut parts = 0;
    let left: Vec<Vec<Node>> = boundaries
        .iter()
        .map(|ring| {
            let mut kept: Vec<Node> = Vec::with_capacity(ring.len());
            // How far the nodes after a cut are moved, whole turns that it made at its end.
            let mut by = [0.0; 2];
            for node in ring {
                let count = kept.len();
                if count >= 2 && kept[count - 2].mesh == node.mesh {
                    kept.pop();
                    let from = kept[count - 2].uv;
                    by = std::array::from_fn(|axis| {
                        let period = periods[axis].unwrap_or(f64::INFINITY);
                        let away = node.uv[axis] - from[axis];
                        -(away / period).round() * periods[axis].unwrap_or(0.0)
                    });
                    continue;
                }
                let uv = [node.uv[0] + by[0], node.uv[1] + by[1]];
                kept.push(Node { uv, ..*node });
            }
            // One that the boundary begins in the middle of.
            let mut ends = 0..kept.len();
            while ends.len() > 3 && kept[ends.start + 1].mesh == kept[ends.end - 2].mesh {
                ends = ends.start + 1..ends.end - 1;
            }
            parts += usize::from(ends.len() < ring.len());
            kept[ends].to_vec()
        })
        .filter(|ring| ring.len() > 3)
        .collect();
    (parts > 1 && !left.is_empty()).then_some(left)
}

/// Draws a face: as the part its sense flag gives where its surface has two, or
/// as the `other`. Where its boundary's chords cross in the chart, `split` is
/// given them, and says whether it asked for a finer boundary: the face is
/// then left undrawn, for the pass that has one.
pub(super) fn draw<F: Clone, E>(
    region: &Region<'_, F>,
    carrier: &impl SurfaceSamples,
    (other, shared): (bool, &mut Shared),
    mut split: impl FnMut(&[Vec<Node>], &mut Decider) -> Result<bool, Refusal>,
    mesh: &mut PreviewMesh<F, E>,
    options: &PreviewOptions,
    dec: &mut Decider,
) -> Result<Option<Drawn>, Refusal> {
    let start = mesh.triangles.len();
    let chord = options.chord_tolerance.to_f64_nearest();
    let surface = &Turning {
        carrier,
        closure: &region.closure,
    };
    let borders: Vec<Vec<usize>> = region
        .boundaries
        .iter()
        .map(|nodes| nodes.iter().map(|node| node.mesh).collect())
        .collect();
    let told = region.same_sense != other;
    let periods = region.closure.periods;
    let bridged = |part: [Uv; 2], dec: &mut Decider| {
        dec.check_deadline()?;
        Bridged::new(carrier, (part, periods), chord, dec)
    };
    let mut whole = None;
    let (mut loops, sense, choice) = match region.natural {
        // All of the surface, facing either way.
        Some(bounds) => {
            let ends = [0, 1].map(|end| bounds.map(|range| range[end]));
            let carrier = whole.insert(bridged(ends, dec)?);
            let bounds = [0, 1].map(|axis| bounds[axis].map(|at| carrier.moved(axis, at)));
            let ring = domain_loop(carrier, bounds, mesh, options, dec)?;
            (vec![ring], told, surface.closed(dec)?)
        }
        None => match outline(region, surface, told, mesh, options, dec)? {
            Ok(outline) => outline,
            Err(chords) => {
                let chords: Vec<Vec<Node>> = chords.into_iter().map(Vec::from).collect();
                return if split(&chords, dec)? {
                    Ok(None)
                } else {
                    Err(failure("the face's boundary crosses itself"))
                };
            }
        },
    };
    weld(&mut loops);
    let mut bounds = bounds_of(&loops)?;
    let carrier = match whole {
        Some(carrier) => carrier,
        None => {
            let carrier = bridged(bounds, dec)?;
            for nodes in &mut loops {
                *nodes = carrier.boundary(nodes, &mesh.positions, dec)?;
            }
            bounds = bounds_of(&loops)?;
            carrier
        }
    };
    let even = Even::new(&carrier, bounds, periods, chord, dec)?;
    for node in loops.iter_mut().flatten() {
        // The triangulation takes no coordinate this close to zero.
        let [u, v] = even.on_crease(even.on_grid(even.stretched(node.uv)));
        let safe = spade::mitigate_underflow(spade::Point2::new(u, v));
        node.uv = [safe.x, safe.y];
    }
    let bounds = bounds.map(|uv| even.on_grid(even.stretched(uv)));
    let (mut cdt, untied) = match join(&loops, dec)? {
        Some(cdt) => (cdt, None),
        None if split(&loops, dec)? => return Ok(None),
        // No finer edge cures it.
        None => {
            let (cdt, untied) = untie(&loops, (&even, even.grid), mesh, options, dec)?;
            (cdt, Some(untied))
        }
    };
    let cut = untied.is_some();
    let mut creases = Vec::new();
    for (axis, places) in even.creases.iter().enumerate() {
        creases.extend(places.iter().map(|at| Crease::new(axis, *at, &mut cdt)));
    }
    let lines = (&mut cdt, &mut creases[..]);
    seed_rectangles(&even, bounds, &loops, lines, mesh, options, dec)?;
    finish_face(
        FaceOutput {
            name: region.name,
            same_sense: sense,
            shared,
            untied,
            creases,
        },
        &even,
        cdt,
        &loops,
        mesh,
        options,
        dec,
    )?;
    let (against, mut border) = covered_once((&borders, cut), start, mesh, dec)?;
    if against {
        let triangles = &mut mesh.triangles[start..];
        for triangle in triangles.iter_mut() {
            triangle.vertices.swap(1, 2);
        }
        triangles.sort_unstable_by_key(|triangle| triangle.vertices);
        border.iter_mut().for_each(|side| side.swap(0, 1));
    }
    Ok(Some(Drawn {
        against: against != (sense != region.same_sense),
        choice,
        border,
    }))
}

/// The lowest and the highest parameters of a face's boundaries.
fn bounds_of(loops: &[Vec<Node>]) -> Result<[Uv; 2], Refusal> {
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
    Ok(bounds)
}

/// How much of a chart two places of one mesh point can be apart and still be one. A
/// search that stops a ten-thousandth of a millimetre short leaves that much on
/// a face ten millimetres wide.
pub(super) const WELD: f64 = 1e-5;

/// Triangulates a face's boundaries, or `None` where two of their chords cross.
fn join(loops: &[Vec<Node>], dec: &mut Decider) -> Result<Option<Cdt>, Refusal> {
    let mut cdt = Cdt::new();
    let mut rings = Vec::with_capacity(loops.len());
    for boundary in loops {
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
            // A chord through another point comes out in two pieces.
            if !ends.is_some_and(|(a, b)| bound(&mut cdt, [a, b])) {
                return Ok(None);
            }
        }
    }
    Ok(Some(cdt))
}

/// Gives a corner one place in the chart wherever the boundaries come to it.
///
/// Two boundaries that touch share a corner, and one that touches itself
/// comes back to its own. Each edge found the corner's parameters for itself,
/// and they differ in their last digits: chords from two places that close
/// together cross. Places of one mesh point are one where they are a [`WELD`]
/// part of the chart apart or less, which the two sides of a seam never are. A
/// boundary then has no chord from a place to itself.
fn weld(loops: &mut [Vec<Node>]) {
    let mut span = [[f64::INFINITY, f64::NEG_INFINITY]; 2];
    for node in loops.iter().flatten() {
        for (axis, [low, high]) in span.iter_mut().enumerate() {
            (*low, *high) = (low.min(node.uv[axis]), high.max(node.uv[axis]));
        }
    }
    let near = span.map(|[low, high]| WELD * (high - low));
    let mut seen: std::collections::BTreeMap<usize, Vec<Uv>> = std::collections::BTreeMap::new();
    for node in loops.iter_mut().flatten() {
        let known = seen.entry(node.mesh).or_default();
        let same = |uv: &&Uv| (0..2).all(|axis| (uv[axis] - node.uv[axis]).abs() <= near[axis]);
        match known.iter().find(same) {
            Some(uv) => node.uv = *uv,
            None => known.push(node.uv),
        }
    }
    for nodes in loops.iter_mut() {
        let one = |a: &Node, b: &Node| (0..2).all(|axis| a.uv[axis].total_cmp(&b.uv[axis]).is_eq());
        nodes.dedup_by(|next, node| one(next, node));
        while nodes.len() > 1 && one(&nodes[0], &nodes[nodes.len() - 1]) {
            nodes.pop();
        }
    }
}

/// Draws a face as the part of its surface its sense flag does not give.
pub(super) fn draw_other<F: Clone, E>(
    region: &Region<'_, F>,
    carrier: &impl SurfaceSamples,
    shared: &mut Shared,
    mesh: &mut PreviewMesh<F, E>,
    options: &PreviewOptions,
    dec: &mut Decider,
) -> Result<Drawn, Refusal> {
    let whole = |_: &[Vec<Node>], _: &mut Decider| Ok(false);
    draw(region, carrier, (true, shared), whole, mesh, options, dec)?
        .ok_or_else(|| failure("the other part of a surface was left undrawn"))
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
    carrier: &'a Bridged<'a, C>,
    stretch: f64,
    /// A third of a turn along each axis that turns.
    third: Uv,
    /// How far apart the lines of its grid are, across each axis.
    grid: Uv,
    /// How long the part of the surface is along each axis.
    lengths: Uv,
    /// Where it turns sharply along each axis, in order and on the grid.
    creases: [Vec<f64>; 2],
    /// The ends of each axis at which the surface can turn sharply and go on, on the grid.
    sharp: [Vec<f64>; 2],
}

impl<C: SurfaceSamples> Even<'_, C> {
    fn new<'a>(
        carrier: &'a Bridged<'a, C>,
        [low, high]: [Uv; 2],
        periods: [Option<f64>; 2],
        chord: f64,
        dec: &mut Decider,
    ) -> Result<Even<'a, C>, Refusal> {
        let mut even = Even {
            carrier,
            stretch: 1.0,
            third: [f64::INFINITY; 2],
            grid: [0.0; 2],
            lengths: [0.0; 2],
            creases: [Vec::new(), Vec::new()],
            sharp: [Vec::new(), Vec::new()],
        };
        let mut chords = [0.0; 2];
        for axis in 0..2 {
            (even.lengths[axis], chords[axis]) =
                even.measure((axis, [low[axis], high[axis]]), [low, high], chord, dec)?;
        }
        for axis in 0..2 {
            let creases = even.turning(axis, [low, high], chord, dec)?;
            if creases.is_empty() {
                continue;
            }
            // At a crease the surface turns and does not bow: no chord goes over it.
            let mut ends = vec![low[axis]];
            ends.extend(&creases);
            ends.push(high[axis]);
            chords[axis] = 0.0;
            for piece in ends.windows(2) {
                let piece = (axis, [piece[0], piece[1]]);
                chords[axis] += even.measure(piece, [low, high], chord, dec)?.1;
            }
            even.creases[axis] = creases;
        }
        let chords = chords.map(|chords| chords.max(1.0));
        let measures = if chords[0].max(chords[1]) <= 1.0 {
            even.lengths
        } else {
            chords
        };
        let speeds = [0, 1].map(|axis| measures[axis] / (high[axis] - low[axis]));
        let ratio = speeds[0] / speeds[1];
        if ratio.is_finite() && ratio > 0.0 {
            // Within a factor of the square root of two of the ratio.
            let (_, exponent) = libm::frexp(ratio * std::f64::consts::SQRT_2);
            even.stretch = libm::ldexp(1.0, (exponent - 1).clamp(-64, 64));
        }
        let [u, v] = periods.map(|period| period.map_or(f64::INFINITY, |period| period / 3.0));
        even.third = [u * even.stretch, v];
        even.rule([low, high]);
        for axis in 0..2 {
            let line = |at: f64| even.on_grid(even.stretched([at; 2]))[axis];
            let ends = [low[axis], high[axis]].map(line);
            let mut lines: Vec<_> = even.creases[axis].iter().map(|at| line(*at)).collect();
            // The two ends of a turn are one place.
            lines.dedup();
            lines.retain(|line| ends[0] < *line && *line < ends[1]);
            let sharp: Vec<f64> = carrier.turning_ends(axis).map(line).collect();
            even.creases[axis] = lines;
            even.sharp[axis] = sharp;
        }
        Ok(even)
    }
    /// How long the surface is along a part of one axis, and how many chords it takes
    /// there at the target.
    fn measure(
        &self,
        (axis, [from, to]): (usize, [f64; 2]),
        [low, high]: [Uv; 2],
        chord: f64,
        dec: &mut Decider,
    ) -> Result<(f64, f64), Refusal> {
        const STEPS: u32 = 16;
        const MOST: u32 = 4096;
        const ROWS: [f64; 3] = [0.25, 0.5, 0.75];
        let mut steps = STEPS;
        loop {
            let mut length = 0.0;
            let mut longer = 0.0;
            let mut bow = 0.0f64;
            let mut missed = 0.0f64;
            for across in ROWS {
                let mut at = |step: f64| {
                    let mut uv = [from + (to - from) * step / f64::from(steps); 2];
                    uv[1 - axis] = low[1 - axis] + (high[1 - axis] - low[1 - axis]) * across;
                    self.carrier.position(uv, dec)
                };
                let mut row: Vec<P> = Vec::with_capacity(steps as usize + 1);
                for step in 0..=steps {
                    row.push(at(f64::from(step))?);
                }
                for (step, pair) in (0..steps).zip(row.windows(2)) {
                    let between = at(f64::from(step) + OUT_OF_STEP)?;
                    length += distance(pair[0], pair[1]);
                    longer += distance(pair[0], between) + distance(between, pair[1]);
                    missed = missed.max(off_chord(between, [pair[0], pair[1]]));
                }
                for three in row.windows(3) {
                    bow = bow.max(off_chord(three[1], [three[0], three[2]]));
                }
            }
            // A thread turns many times, and steps of about a turn each see a line. A
            // place out of step with them is off that line, and finer steps follow it.
            // Where steps see the surface, such a place bows from its chord by under a
            // quarter of what two steps bow.
            let aliased = missed > chord && missed > 0.3 * bow;
            if (longer > 1.1 * length && longer - length > chord || aliased) && steps < MOST {
                steps *= 2;
                continue;
            }
            // The bow of a chord goes with the square of its length, and each of these
            // spans two steps.
            let chords = f64::from(steps) * 0.5 * (2.0 * bow / chord).sqrt();
            return Ok((length / ROWS.len() as f64, chords));
        }
    }
    /// Lays a grid over the part of the chart between two corners: powers of two,
    /// some 10,000,000,000,000 to the part's own size, so that a place on it takes
    /// no rounding and none moves by more than its own last digits.
    fn rule(&mut self, [low, high]: [Uv; 2]) {
        const DIGITS: i32 = 44;
        let [low, high] = [low, high].map(|uv| self.stretched(uv));
        self.grid = std::array::from_fn(|axis| {
            let (_, exponent) = libm::frexp(high[axis] - low[axis]);
            libm::ldexp(1.0, exponent - DIGITS)
        });
    }
    /// Where the part of the carrier between two corners has a crease along an axis: a
    /// place the surface can turn at and does, by enough that a triangle across it
    /// could miss the chord target.
    fn turning(
        &self,
        axis: usize,
        [low, high]: [Uv; 2],
        chord: f64,
        dec: &mut Decider,
    ) -> Result<Vec<f64>, Refusal> {
        let onto = [low[axis], high[axis]];
        let mut places = self.carrier.corners(axis);
        dec.charge_traversal(places.len() as u64)?;
        places.retain(|at| onto[0] < *at && *at < onto[1]);
        let mut creases: Vec<f64> = self.carrier.ends(axis).collect();
        for at in places {
            if self.turns_at((axis, at), [low, high], chord, dec)? {
                creases.push(at);
            }
        }
        creases.sort_by(f64::total_cmp);
        Ok(creases)
    }
    /// Whether the surface turns sharply at a place along one axis. A triangle that
    /// reaches `a` and `b` far to either side of a fold is off it by no more than the
    /// angle times `a * b / (a + b)`, and none reaches further than the surface.
    fn turns_at(
        &self,
        (axis, at): (usize, f64),
        [low, high]: [Uv; 2],
        chord: f64,
        dec: &mut Decider,
    ) -> Result<bool, Refusal> {
        const STATIONS: u32 = 5;
        let beside = libm::ldexp(high[axis] - low[axis], -20);
        let part = (at - low[axis]) / (high[axis] - low[axis]);
        let reach = self.lengths[axis] * part * (1.0 - part);
        for station in 0..STATIONS {
            let across = (f64::from(station) + 0.5) / f64::from(STATIONS);
            let mut normal = |by: f64| {
                let mut uv = [at + by; 2];
                uv[1 - axis] = low[1 - axis] + (high[1 - axis] - low[1 - axis]) * across;
                optional(self.carrier.normal(uv, dec))
            };
            if let (Some(before), Some(after)) = (normal(-beside)?, normal(beside)?) {
                let turn = norm(cross(before, after)).atan2(dot(before, after));
                if turn * reach > chord {
                    return Ok(true);
                }
            }
        }
        Ok(false)
    }
    /// How near a crease a place is that is on it, along each axis: the grid has some 2^44
    /// lines, and a search finds about 2^30 of them.
    fn near(&self) -> Uv {
        self.grid.map(|grid| grid * f64::from(1 << 14))
    }
    /// A place that is on a crease but for the digits a search loses is on it.
    fn on_crease(&self, mut uv: Uv) -> Uv {
        for (axis, creases) in self.creases.iter().enumerate() {
            let near = self.near()[axis];
            let next = creases.partition_point(|at| *at < uv[axis] - near);
            if let Some(at) = creases.get(next).filter(|at| **at <= uv[axis] + near) {
                uv[axis] = *at;
            }
        }
        uv
    }
    fn stretched(&self, [u, v]: Uv) -> Uv {
        [u * self.stretch, v]
    }
    fn source(&self, [u, v]: Uv) -> Uv {
        [u / self.stretch, v]
    }
}

impl<C: SurfaceSamples> SurfaceSamples for Even<'_, C> {
    fn reach(&self) -> Uv {
        self.third
    }
    fn on_grid(&self, uv: Uv) -> Uv {
        std::array::from_fn(|axis| {
            let on = (uv[axis] / self.grid[axis]).round() * self.grid[axis];
            if on.is_finite() { on } else { uv[axis] }
        })
    }
    fn sharp(&self, uv: Uv) -> u8 {
        let near = self.near();
        let mut on = 0;
        for axis in 0..2 {
            for (end, at) in self.sharp[axis].iter().enumerate() {
                if (at - uv[axis]).abs() <= near[axis] {
                    on |= 1 << (2 * axis + end);
                }
            }
        }
        on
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

/// The same points moved in the chart.
fn moved(nodes: &[Node], by: Uv) -> impl DoubleEndedIterator<Item = Node> + '_ {
    nodes.iter().map(move |node| Node {
        uv: [node.uv[0] + by[0], node.uv[1] + by[1]],
        ..*node
    })
}

/// A place along a chord that is in step with no number of turns. The middle and the
/// quarters of a thread of eight turns lie in one straight line, along its axis. The
/// golden section is as far from every simple fraction as a place can be.
pub(super) const OUT_OF_STEP: f64 = 0.381_966_011_250_105_1;

/// Whether a chord cuts off more than about a quarter turn of its curve, by the
/// way over the curve's quarter points. However small the curve is, fewer chords
/// than that no longer show which way it goes round.
pub(super) fn turns_far(ends: [P; 2], middle: P, quarters: [P; 2]) -> bool {
    let way = [ends[0], quarters[0], middle, quarters[1], ends[1]];
    let length: f64 = way.windows(2).map(|pair| distance(pair[0], pair[1])).sum();
    length > distance(ends[0], ends[1]) * 1.15
}

/// The fewest chords an edge may be drawn as: one that bounds a loop alone, or
/// with one other, must not be a single chord, or the loop would enclose nothing.
pub(super) fn fewest_chords(edges_of_loop: usize) -> u32 {
    match edges_of_loop {
        1 => 4,
        2 => 2,
        _ => 1,
    }
}

/// Halvings up to which [`turns_far`] is asked: past them a curve that turns
/// back on itself has a corner there, which no chord follows.
pub(super) const TURN_DEPTH: u32 = 4;

/// The line a chart draws for a pole, once round, as a rim whose every node is
/// the pole's one point. It lies at the first height across the frame, and the
/// face reaches to the second.
///
/// It is split as the parallel halfway to the face's other end is: left as one
/// chord, it would have whole rows of stations joined to its two ends, and on
/// a curved surface such a fan stands up as a fin.
fn pole_line(
    pole: usize,
    [at, end]: [f64; 2],
    frame: &Frame,
    carrier: &impl SurfaceSamples,
    options: &PreviewOptions,
    dec: &mut Decider,
) -> Result<Vec<Node>, Refusal> {
    let halfway = (at + end) * 0.5;
    let ends = [0.0, 1.0].map(|turn| frame.back([turn, halfway]));
    let between = seam_places(carrier, ends, options, dec)?;
    let mut places = vec![ends[0]];
    places.extend(at_least(POLE_CHORDS, between, |t| frame.back([t, halfway])));
    places.push(ends[1]);
    Ok(places
        .into_iter()
        .map(|uv| Node {
            uv: frame.back([frame.to(uv)[0], at]),
            mesh: pole,
        })
        .collect())
}

/// Where to split a pole's line between two turns of its own longitude, with
/// the ends, in no fewer chords than asked. See [`pole_line`].
pub(super) fn pole_stations(
    pole: Uv,
    (end, fewest): (f64, u32),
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
    let between: Vec<f64> = places.into_iter().map(|place| place[axis]).collect();
    let ends = halfway.map(|uv| uv[axis]);
    Ok(std::iter::once(ends[0])
        .chain(at_least(fewest, between, |t| {
            ends[0] + (ends[1] - ends[0]) * t
        }))
        .chain([ends[1]])
        .collect())
}

/// Chords of a pole's line in a whole turn, at the least. No side of a triangle spans
/// much more than that, however small the face is against the chord target: see
/// [`SurfaceSamples::reach`].
pub(super) const POLE_CHORDS: u32 = 4;

/// The places between a line's ends, or even ones where those make fewer chords than
/// it needs.
fn at_least<T>(fewest: u32, places: Vec<T>, even: impl Fn(f64) -> T) -> Vec<T> {
    if places.len() + 1 >= fewest as usize {
        return places;
    }
    (1..fewest)
        .map(|i| even(f64::from(i) / f64::from(fewest)))
        .collect()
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
pub(crate) fn optional<T>(result: Result<T, Refusal>) -> Result<Option<T>, Refusal> {
    match result {
        Ok(value) => Ok(Some(value)),
        Err(reason) if control(&reason) => Err(reason),
        Err(_) => Ok(None),
    }
}

/// The whole turns that can bring a stretch of one axis over another stretch.
#[expect(clippy::cast_possible_truncation)]
pub(super) fn turns_over([low, high]: [f64; 2], onto: [f64; 2], period: Option<f64>) -> Range<i64> {
    period.map_or(0..1, |period| {
        let first = ((onto[0] - high) / period).ceil() as i64;
        let last = ((onto[1] - low) / period).floor() as i64;
        first..last + 1
    })
}

#[expect(clippy::cast_precision_loss)]
fn by_turns(turns: [i64; 2], periods: [Option<f64>; 2]) -> Uv {
    std::array::from_fn(|axis| turns[axis] as f64 * periods[axis].unwrap_or(0.0))
}

/// Whether a cut meets a trim, on any turn, but at the cut's own ends.
fn meets(trim: &[Node], periods: [Option<f64>; 2], [from, to]: [Uv; 2]) -> bool {
    let orient =
        |a: Uv, b: Uv, c: Uv| (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]);
    let own = |uv: Uv| [from, to].iter().any(|end| near(*end, uv));
    let span = |a: Uv, b: Uv| [0, 1].map(|i| [a[i].min(b[i]), a[i].max(b[i])]);
    let cut = span(from, to);
    trim.windows(2).any(|pair| {
        if pair[0].mesh == pair[1].mesh {
            return false;
        }
        let chord = span(pair[0].uv, pair[1].uv);
        let [u, v] = [0, 1].map(|i| turns_over(chord[i], cut[i], periods[i]));
        u.flat_map(|u| v.clone().map(move |v| [u, v])).any(|turns| {
            let by = by_turns(turns, periods);
            let [a, b] = [pair[0].uv, pair[1].uv].map(|uv| [uv[0] + by[0], uv[1] + by[1]]);
            if own(a) || own(b) {
                return false;
            }
            orient(from, to, a) * orient(from, to, b) <= 0.0
                && orient(a, b, from) * orient(a, b, to) <= 0.0
        })
    })
}

/// Those of some chords that cross or touch another with which they have no end in
/// common, and whether they cross one. An end is one where its two places are no more than a `near` part of the
/// chart apart: each use of an edge found its own, to a search's digits.
pub(super) fn crossing(
    chords: impl Iterator<Item = [Node; 2]>,
    near: f64,
    dec: &mut Decider,
) -> Result<Vec<([Node; 2], bool)>, Refusal> {
    let mut chords: Vec<[Node; 2]> = chords.collect();
    let near: Uv = std::array::from_fn(|i| {
        let places = chords.iter().flatten().map(|node| node.uv[i]);
        let low = places.clone().fold(f64::INFINITY, f64::min);
        near * (places.fold(f64::NEG_INFINITY, f64::max) - low)
    });
    let one = |a: &Node, b: &Node| {
        a.mesh == b.mesh && (0..2).all(|i| (a.uv[i] - b.uv[i]).abs() <= near[i])
    };
    chords.retain(|[a, b]| !one(a, b));
    let span = |c: &[Node; 2]| [c[0].uv[0].min(c[1].uv[0]), c[0].uv[0].max(c[1].uv[0])];
    chords.sort_by(|a, b| span(a)[0].total_cmp(&span(b)[0]));
    let orient =
        |a: Uv, b: Uv, c: Uv| (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]);
    let within = |a: Uv, b: Uv, c: Uv| {
        (a[0].min(b[0])..=a[0].max(b[0])).contains(&c[0])
            && (a[1].min(b[1])..=a[1].max(b[1])).contains(&c[1])
    };
    let mut found = vec![None; chords.len()];
    let mut tests = 0u64;
    for (i, p) in chords.iter().enumerate() {
        let reach = span(p)[1];
        let ahead = chords.iter().enumerate().skip(i + 1);
        for (j, q) in ahead.take_while(|(_, q)| span(q)[0] <= reach) {
            tests += 1;
            if p.iter().any(|n| q.iter().any(|m| one(n, m))) {
                continue;
            }
            let [p0, p1, q0, q1] = [p[0].uv, p[1].uv, q[0].uv, q[1].uv];
            let d = [
                orient(q0, q1, p0),
                orient(q0, q1, p1),
                orient(p0, p1, q0),
                orient(p0, p1, q1),
            ];
            let proper = d[0] * d[1] < 0.0 && d[2] * d[3] < 0.0;
            let touching = (d[0] == 0.0 && within(q0, q1, p0))
                || (d[1] == 0.0 && within(q0, q1, p1))
                || (d[2] == 0.0 && within(p0, p1, q0))
                || (d[3] == 0.0 && within(p0, p1, q1));
            if proper || touching {
                for at in [i, j] {
                    found[at] = Some(proper || found[at] == Some(true));
                }
            }
        }
    }
    dec.charge_traversal(tests + chords.len() as u64)?;
    let found = chords.into_iter().zip(found);
    Ok(found
        .filter_map(|(chord, crosses)| Some((chord, crosses?)))
        .collect())
}

/// The chords of a face's boundaries that cross the same boundaries a turn on.
///
/// In space the two are one curve, which there crosses itself. It then has no left
/// side all along, and the part of the chart that it seems to bound lies over
/// itself. Only a boundary that reaches past one turn can do so.
fn overruns(
    boundaries: &[Vec<Node>],
    periods: [Option<f64>; 2],
    dec: &mut Decider,
) -> Result<Vec<[Node; 2]>, Refusal> {
    let mut found = Vec::new();
    for ring in boundaries {
        for (axis, period) in periods.iter().enumerate() {
            let Some(period) = *period else { continue };
            let places = || ring.iter().map(|node| node.uv[axis]);
            let low = places().fold(f64::INFINITY, f64::min);
            let high = places().fold(f64::NEG_INFINITY, f64::max);
            if high - low <= period * (1.0 + 1e-6) {
                continue;
            }
            let mut by = [0.0; 2];
            by[axis] = period;
            let next: Vec<Node> = moved(ring, by).collect();
            // The line a chart draws for a pole has no length to cross.
            let both = ring.windows(2).chain(next.windows(2));
            let both = both.filter(|pair| pair[0].mesh != pair[1].mesh);
            let met = crossing(both.map(|pair| [pair[0], pair[1]]), 0.01, dec)?;
            found.extend(met.into_iter().map(|(chord, _)| chord));
        }
    }
    Ok(found)
}

/// Whether two places of a chart are one, but for the rounding of whole turns.
fn near(a: Uv, b: Uv) -> bool {
    (0..2).all(|i| (a[i] - b[i]).abs() <= 1e-12 * (1.0 + a[i].abs()))
}

/// Brings every hole onto the turn where it lies inside the widest boundary.
/// Each trim starts on a turn of its own, and a hole left a turn away from its
/// face is drawn as a second piece of it.
///
/// A line through a point of the hole crosses the outline at places that say at
/// once for which turns the point is inside.
#[expect(clippy::cast_possible_truncation, clippy::cast_precision_loss)]
fn gather(
    loops: &mut [Vec<Node>],
    periods: [Option<f64>; 2],
    dec: &mut Decider,
) -> Result<(), Refusal> {
    if periods.iter().all(Option::is_none) {
        return Ok(());
    }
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
        return Ok(());
    };
    let (before, rest) = loops.split_at_mut(outer);
    let [outer, after @ ..] = rest else {
        return Ok(());
    };
    // Turns are counted along one axis at a time, over all of the other.
    let line = usize::from(periods[0].is_none());
    let across = 1 - line;
    let reach = span(outer, across);
    let corners: HashSet<usize> = outer.iter().map(|node| node.mesh).collect();
    for ring in before.iter_mut().chain(after) {
        dec.charge_traversal((ring.len() + outer.len()) as u64)?;
        // A corner that the hole has in common with the outline is on neither side
        // of it: the point asked about is the one farthest from any of them.
        let shared: Vec<Uv> = (ring.iter())
            .filter(|node| corners.contains(&node.mesh))
            .map(|node| node.uv)
            .collect();
        let clear = |at: Uv| {
            let away = shared
                .iter()
                .map(|corner| (at[0] - corner[0]).hypot(at[1] - corner[1]));
            away.fold(f64::INFINITY, f64::min)
        };
        let mut at = ring[0].uv;
        for node in &ring[1..] {
            if clear(node.uv) > clear(at) {
                at = node.uv;
            }
        }
        let mut found = None;
        for over in turns_over([at[across]; 2], reach, periods[across]) {
            let height = at[across] + over as f64 * periods[across].unwrap_or(0.0);
            // Where the outline crosses the line, in turns from the point.
            let period = periods[line].unwrap_or(1.0);
            let mut crossed: Vec<f64> = Vec::new();
            for i in 0..outer.len() {
                let [a, b] = [outer[i].uv, outer[(i + 1) % outer.len()].uv];
                if (a[across] > height) != (b[across] > height) {
                    let along = (height - a[across]) / (b[across] - a[across]);
                    let place = a[line] + along * (b[line] - a[line]);
                    crossed.push((place - at[line]) / period);
                }
            }
            crossed.sort_unstable_by(f64::total_cmp);
            for [enter, leave] in crossed.as_chunks::<2>().0 {
                let first = enter.ceil();
                if first < *leave {
                    let mut turns = [0; 2];
                    turns[line] = first as i64;
                    turns[across] = over;
                    let far = turns[0].abs() + turns[1].abs();
                    if found.is_none_or(|(least, _)| far < least) {
                        found = Some((far, turns));
                    }
                }
            }
        }
        if let Some((_, turns)) = found {
            let by = by_turns(turns, periods);
            *ring = moved(ring, by).collect();
        }
    }
    Ok(())
}

/// Turns a rim, whose last station repeats its first one turn on, to start at
/// another of its stations, on the turns given.
fn turn_to(mut rim: Vec<Node>, (station, turns): (usize, [i64; 2]), frame: &Frame) -> Vec<Node> {
    rim.pop();
    let count = rim.len();
    let [on, next, last] =
        [[0, 0], [1, 0], [1, 0]].map(|[s, t]| frame.shift([turns[0] + s, turns[1] + t]));
    let mut turned: Vec<Node> = moved(&rim[station..], on).collect();
    turned.extend(moved(&rim[..station], next));
    turned.extend(moved(&rim[station..=station], last));
    debug_assert_eq!(turned.len(), count + 1);
    turned
}

/// Cuts the band between two rims open, from a station of the one to a station
/// of the other: a point made on a rim here would be missing from the face
/// across the edge. A pole is a rim too, all in one point. The points made along
/// the cut are display samples, not new pickable B-rep edges.
fn open_band<C: SurfaceSamples, F, E>(
    [low, high]: [Vec<Node>; 2],
    holes: &[Vec<Node>],
    frame: &Frame,
    surface: &Turning<'_, C>,
    mesh: &mut PreviewMesh<F, E>,
    options: &PreviewOptions,
    dec: &mut Decider,
) -> Result<Vec<Node>, Refusal> {
    // A straight cut where nothing is in its way. Boundaries that cross are for
    // the drawing to find, which asks for finer ones.
    let straight = straight_cut([&low, &high], frame);
    let ends = [
        low[0].uv,
        moved(
            &high[straight.high.0..=straight.high.0],
            frame.shift(straight.high.1),
        )
        .next()
        .map_or(low[0].uv, |node| node.uv),
    ];
    let trims = || [&low, &high].into_iter().chain(holes);
    dec.charge_traversal(trims().map(Vec::len).sum::<usize>() as u64)?;
    let blocked = trims().any(|trim| meets(trim, surface.closure.periods, ends));
    let cut = if blocked {
        way_across([&low, &high], holes, frame, dec)?.unwrap_or(straight)
    } else {
        straight
    };
    let mut ring = turn_to(low, cut.low, frame);
    let high = turn_to(high, cut.high, frame);
    // The seam between the rims is one row of carrier points on both sides of
    // the region.
    let places: Vec<Uv> = std::iter::once(high[0].uv)
        .chain(cut.places.iter().rev().map(|at| frame.back(*at)))
        .chain([ring[0].uv])
        .collect();
    let mut side = Vec::new();
    for (i, pair) in places.windows(2).enumerate() {
        side.extend(seam_line(
            surface.carrier,
            [pair[0], pair[1]],
            mesh,
            options,
            dec,
        )?);
        if i + 2 < places.len() {
            side.push(Node {
                uv: pair[1],
                mesh: push(mesh, surface.carrier.position(pair[1], dec)?, options)?,
            });
        }
    }
    ring.extend(moved(&side, frame.shift([1, 0])).rev());
    ring.extend(high.into_iter().rev());
    ring.extend(side);
    Ok(ring)
}

/// The cut from the low rim's first station to the nearest one of the high rim.
#[expect(clippy::cast_possible_truncation)]
fn straight_cut([low, high]: [&[Node]; 2], frame: &Frame) -> Cut {
    let up = if frame.ring {
        let [from, to] = [low, high].map(|rim| mean_height(rim, frame));
        (turn_above(to - from) - (to - from)).round() as i64
    } else {
        0
    };
    let from = frame.to(low[0].uv)[0];
    let away = |i: usize| from - frame.to(high[i].uv)[0];
    let nearest = (0..high.len() - 1)
        .min_by(|&a, &b| {
            let off = |i: usize| (away(i) - away(i).round()).abs();
            off(a).total_cmp(&off(b))
        })
        .unwrap_or(0);
    Cut {
        low: (0, [0, 0]),
        high: (nearest, [away(nearest).round() as i64, up]),
        places: Vec::new(),
    }
}

/// Checks that a drawn face covers the inside of its boundary once.
///
/// Every side of its triangles is shared by two of them that run it opposite
/// ways, or is a chord of the boundary with one triangle on it. The boundary
/// keeps the face on its left, so each of its chords is run the same way by
/// that triangle: with a hole on the wrong side, some would be run backwards.
/// Where all of them are, the triangles face against the boundary, and the answer
/// is true. With it come the sides along the boundary, as the triangles run them.
///
/// Where the boundary was cut because it crosses itself, two pieces of it can lie on
/// one line. Four triangles meet there, two that run the side each way: they cancel,
/// and only what is left over counts.
fn covered_once<F, E>(
    (borders, cut): (&[Vec<usize>], bool),
    start: usize,
    mesh: &PreviewMesh<F, E>,
    dec: &mut Decider,
) -> Result<(bool, Vec<[usize; 2]>), Refusal> {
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
    let mut border = Vec::new();
    for side in runs.chunk_by(|a, b| a.0 == b.0) {
        let mut counts = [0; 4];
        for (_, kind) in side {
            counts[*kind] += 1;
        }
        let [mut there, mut back, mut chord, mut chord_back] = counts;
        if cut {
            for [one, other] in [[&mut there, &mut back], [&mut chord, &mut chord_back]] {
                let both = (*one).min(*other);
                *one -= both;
                *other -= both;
            }
        }
        if chord == chord_back && there == back && there <= 1 {
            continue;
        }
        let [low, high] = side[0].0;
        border.extend(std::iter::repeat_n([low, high], there));
        border.extend(std::iter::repeat_n([high, low], back));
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
    Ok((against, border))
}

/// The outline of a face with no boundary of its own, cut open along its
/// chart's limits. Two limits that are one curve in space share its points,
/// and a limit that is one point in space is drawn as that point.
fn domain_loop<F, E>(
    carrier: &impl SurfaceSamples,
    [[left, right], [low, high]]: [[f64; 2]; 2],
    mesh: &mut PreviewMesh<F, E>,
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
        let mut fine = follows([first, last], actual, quarters, target);
        if fine {
            let between = carrier.position(at(a + (b - a) * OUT_OF_STEP), dec)?;
            fine = off_chord(between, [first, last]) <= target;
        }
        if fine {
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
fn seam_line<F, E>(
    carrier: &impl SurfaceSamples,
    ends: [Uv; 2],
    body: &mut PreviewMesh<F, E>,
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
    use crate::Triangle;
    use std::f64::consts::TAU;

    type Drawing = PreviewMesh<u8, ()>;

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
        fn normal(&self, [u, v]: Uv, _: &mut Decider) -> Result<P, Refusal> {
            let [out, up] = if self.ring > 0.0 {
                [v.cos(), v.sin()]
            } else {
                [1.0, 0.0]
            };
            Ok([out * u.cos(), out * u.sin(), up])
        }
    }

    /// How a perforated tube comes out: its drawn area and its true one. The holes
    /// lie in rows round it, every other row half a step on, and overlap so that
    /// they block every straight line, along the tube and round it.
    fn perforated(ring: f64, rows: u32, around: u32) -> [f64; 2] {
        let carrier = Tube { ring, radius: 4.0 };
        let options = PreviewOptions::default();
        let dec = &mut Decider::default();
        let mut mesh = Drawing::default();
        let mut boundaries = Vec::new();
        let mut rim = |at: &dyn Fn(f64) -> Uv, closed: bool, dec: &mut Decider| {
            let mut nodes: Vec<Node> = (0..64)
                .map(|i| {
                    let uv = at(TAU * f64::from(i) / 64.0);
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
        let [step, pitch] = [TAU / f64::from(around), TAU / f64::from(rows)];
        let mut removed = 0.0;
        for row in 0..rows {
            for i in 0..around {
                let centre = [
                    step * (f64::from(i) + 0.5 * f64::from(row % 2)),
                    pitch * f64::from(row),
                ];
                let reach = [step * 0.26, pitch * 0.52];
                // Clockwise, with the face on its left. Each a turn away from the
                // last.
                let turns = TAU * (f64::from(i) - 2.0);
                let corner = std::f64::consts::PI / 64.0;
                let hole = |t: f64| {
                    [
                        centre[0] + reach[0] * t.cos() + turns,
                        centre[1] - reach[1] * t.sin(),
                    ]
                };
                boundaries.push(rim(&hole, true, dec));
                // A tube's width goes with the cosine round it: the hole takes
                // its middle's, less what the curve of that takes off.
                let polygon = 64.0 * corner.sin() * corner.cos() * reach[0] * reach[1];
                let out = if ring > 0.0 {
                    ring + 4.0 * centre[1].cos() * (1.0 - reach[1] * reach[1] / 8.0)
                } else {
                    1.0
                };
                removed += 4.0 * out * polygon;
            }
        }
        let whole = if ring > 0.0 {
            TAU * TAU * ring * 4.0
        } else {
            boundaries.push(rim(&|t| [t, -pitch], false, dec));
            boundaries.push(rim(&|t| [7.0 * TAU - t, TAU], false, dec));
            TAU * 4.0 * (TAU + pitch)
        };
        let charts = ([Some(TAU), (ring > 0.0).then_some(TAU)], [None; 2]);
        let region = Region {
            name: &0,
            same_sense: true,
            boundaries,
            vertex: None,
            natural: None,
            closure: Closure::of(charts, 0.0, [0.0; 2]),
            corners: &Corners::new(),
        };
        let mut shared = Shared::of(&mesh);
        let whole_pass = |_: &[Vec<Node>], _: &mut Decider| Ok(false);
        let drawn = draw(
            &region,
            &carrier,
            (false, &mut shared),
            whole_pass,
            &mut mesh,
            &options,
            dec,
        );
        let drawn =
            drawn.unwrap_or_else(|reason| panic!("ring {ring}, {rows} by {around}: {reason:?}"));
        assert!(!drawn.unwrap().against);
        let area = mesh
            .triangles
            .iter()
            .map(|triangle| {
                let [a, b, c] = triangle.vertices.map(|i| mesh.positions[i]);
                let [u, v]: [P; 2] = [b, c].map(|p| std::array::from_fn(|i| p[i] - a[i]));
                let part = |i: usize, j: usize| u[i] * v[j] - u[j] * v[i];
                part(0, 1).hypot(part(1, 2)).hypot(part(2, 0)) * 0.5
            })
            .sum();
        [area, whole - removed]
    }

    /// The flank of a thread: a strip 0.6 wide that goes round nearly 16 times, as in
    /// public part 00000776. Steps of a sixteenth of it see a line.
    #[test]
    fn a_thread_is_stretched_by_all_its_turns() {
        struct Flank;
        impl SurfaceSamples for Flank {
            fn position(&self, [u, v]: Uv, _: &mut Decider) -> Result<P, Refusal> {
                let [out, turn] = [1.2 + 0.6 * u, 15.7 * TAU * v];
                Ok([out * turn.cos(), out * turn.sin(), 12.7 * v])
            }
            fn normal(&self, _: Uv, _: &mut Decider) -> Result<P, Refusal> {
                unreachable!("no angle is asked for")
            }
        }
        let bounds = [[0.0; 2], [1.0; 2]];
        let dec = &mut Decider::default();
        let flank = Bridged::new(&Flank, (bounds, [None; 2]), 0.01, dec).unwrap();
        let even = Even::new(&flank, bounds, [None; 2], 0.01, dec).unwrap();
        // A chord of 0.01 of sag spans 0.23 of a turn's angle: some 430 of them.
        let chords = 1.0 / even.stretch;
        assert!((256.0..=1024.0).contains(&chords), "{chords}");
    }

    /// A band that goes round 208 times, thirteen in each of sixteen steps. Places
    /// out of step by the golden section then fall near one line too, as on a coil
    /// of public part 00005573.
    #[test]
    fn a_coil_is_stretched_by_all_its_turns() {
        struct Coil;
        impl SurfaceSamples for Coil {
            fn position(&self, [u, v]: Uv, _: &mut Decider) -> Result<P, Refusal> {
                let turn = 208.0 * TAU * v;
                Ok([5.0 * turn.cos(), 5.0 * turn.sin(), 416.0 * v + 1.8 * u])
            }
            fn normal(&self, _: Uv, _: &mut Decider) -> Result<P, Refusal> {
                unreachable!("no angle is asked for")
            }
        }
        let bounds = [[0.0; 2], [1.0; 2]];
        let dec = &mut Decider::default();
        let coil = Bridged::new(&Coil, (bounds, [None; 2]), 1.0, dec).unwrap();
        let even = Even::new(&coil, bounds, [None; 2], 1.0, dec).unwrap();
        assert!(even.lengths[1] > 6000.0, "{:?}", even.lengths);
        // A chord of 1 mm of sag spans some 6 of the 31 round a turn.
        let chords = 1.0 / even.stretch;
        assert!((512.0..=4096.0).contains(&chords), "{chords}");
    }

    /// A hole that touches the outline in one corner, and starts there a turn away
    /// from its face, as those of public part 00000445 do once it is drilled.
    #[test]
    fn a_hole_that_starts_on_a_corner_of_the_outline_comes_to_its_turn() {
        use std::f64::consts::FRAC_PI_2;
        let ring = |first: usize, places: &[Uv]| -> Vec<Node> {
            let nodes = places.iter().enumerate();
            nodes
                .map(|(i, &uv)| Node {
                    uv,
                    mesh: first + i,
                })
                .collect()
        };
        let outline = ring(
            0,
            &[
                [-FRAC_PI_2, 0.0],
                [0.7, 2.0],
                [0.7, 9.0],
                [-5.5, 9.0],
                [-5.5, -9.0],
                [0.7, -9.0],
                [0.7, -2.0],
            ],
        );
        let corner = TAU - FRAC_PI_2;
        let mut hole = ring(10, &[[corner, 0.0], [4.2, 2.5], [4.2, -2.5]]);
        hole[0].mesh = outline[0].mesh;
        let mut loops = [outline, hole];
        gather(&mut loops, [Some(TAU), None], &mut Decider::default()).unwrap();
        for (node, u) in loops[1].iter().zip([corner, 4.2, 4.2]) {
            assert!((node.uv[0] - (u - TAU)).abs() < 1e-12, "{:?}", node.uv);
        }
    }

    /// The way through winds as far round, and round a ring as often through its
    /// hole, as the holes make it.
    #[test]
    fn a_tube_opens_between_holes_that_block_every_straight_cut() {
        for ring in [0.0, 12.0] {
            for (rows, around) in [(2, 5), (4, 4), (10, 8), (20, 6), (40, 3), (6, 40)] {
                let [area, expected] = perforated(ring, rows, around);
                assert!(
                    (area - expected).abs() < expected * 0.01,
                    "ring {ring}, {rows} rows of {around}: {area} of {expected}"
                );
            }
        }
    }

    /// A rim that runs on past its start and comes back under it crosses itself in
    /// space, but in the chart only its own next turn. It bounds nothing.
    #[test]
    fn a_rim_that_crosses_its_own_next_turn_is_not_drawn() {
        let carrier = Tube {
            ring: 0.0,
            radius: 4.0,
        };
        let options = PreviewOptions::default();
        let dec = &mut Decider::default();
        for crossed in [false, true] {
            let mut mesh = Drawing::default();
            let mut rim = |places: Vec<Uv>, dec: &mut Decider| {
                let mut nodes: Vec<Node> = Vec::new();
                for &uv in &places[..places.len() - 1] {
                    let point = carrier.position(uv, dec).unwrap();
                    let mesh = push(&mut mesh, point, &options).unwrap();
                    nodes.push(Node { uv, mesh });
                }
                let uv = places[places.len() - 1];
                nodes.push(Node { uv, ..nodes[0] });
                nodes
            };
            let round = |height: f64| (0..=64).map(move |i| [TAU * f64::from(i) / 64.0, height]);
            let low = rim(round(0.0).collect(), dec);
            let mut high: Vec<Uv> = round(5.0).collect();
            if crossed {
                let end = high.pop().unwrap();
                high.extend([[TAU + 0.3, 5.5], [TAU + 0.3, 4.5], end]);
            }
            high.reverse();
            let high = rim(high, dec);
            let region = Region {
                name: &0,
                same_sense: true,
                boundaries: vec![low, high],
                vertex: None,
                natural: None,
                closure: Closure::of(([Some(TAU), None], [None; 2]), 0.0, [0.0; 2]),
                corners: &Corners::new(),
            };
            let mut shared = Shared::of(&mesh);
            let whole_pass = |_: &[Vec<Node>], _: &mut Decider| Ok(false);
            let drawn = draw(
                &region,
                &carrier,
                (false, &mut shared),
                whole_pass,
                &mut mesh,
                &options,
                dec,
            );
            match drawn {
                Ok(Some(_)) => assert!(!crossed),
                Ok(None) => panic!("no finer pass was asked for"),
                Err(refusal) => {
                    let expected = crossed && refusal.detail.contains("crosses itself");
                    assert!(expected, "{crossed}: {refusal:?}");
                }
            }
        }
    }

    /// A strip whose upper edge runs under its lower one for a while, by `under`: the
    /// area drawn, each triangle by the way it faces, or why there is none.
    fn strip(under: f64) -> Result<f64, Refusal> {
        let carrier = Tube {
            ring: 0.0,
            radius: 4.0,
        };
        let options = PreviewOptions::default();
        let dec = &mut Decider::default();
        let mut mesh = Drawing::default();
        let along = |i: u32| f64::from(i) / 32.0;
        let low = (0..=32).map(|i| [along(i), 0.0]);
        // It comes down to the lower edge, crosses it twice and ends on it.
        let high = (1..32).rev().map(|i| {
            let height = match i {
                26 => 0.01,
                27..=30 => -under,
                31 => 0.001,
                _ => 1.0 - along(i),
            };
            [along(i), height]
        });
        let mut nodes: Vec<Node> = Vec::new();
        for uv in low.chain(high).chain([[0.0, 1.0]]) {
            let point = carrier.position(uv, dec)?;
            nodes.push(Node {
                uv,
                mesh: push(&mut mesh, point, &options)?,
            });
        }
        nodes.push(nodes[0]);
        let region = Region {
            name: &0,
            same_sense: true,
            boundaries: vec![nodes],
            vertex: None,
            natural: None,
            closure: Closure::of(([Some(TAU), None], [None; 2]), 0.0, [0.0; 2]),
            corners: &Corners::new(),
        };
        let mut shared = Shared::of(&mesh);
        let no_finer = |_: &[Vec<Node>], _: &mut Decider| Ok(false);
        let drawn = draw(
            &region,
            &carrier,
            (false, &mut shared),
            no_finer,
            &mut mesh,
            &options,
            dec,
        )?;
        assert!(!drawn.unwrap().against);
        // Seen from the axis: a triangle that faces back counts against the rest.
        let area = mesh.triangles.iter().map(|triangle| {
            let [a, b, c] = triangle.vertices.map(|i| mesh.positions[i]);
            let turn = |p: P| [p[1].atan2(p[0]) * 4.0, p[2]];
            let [a, b, c] = [a, b, c].map(turn);
            ((b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])) * 0.5
        });
        Ok(area.sum())
    }

    /// Edges that cross by less than the chord target are drawn as touching, and the
    /// face still closes up to its boundary. A wide flap is no accuracy.
    #[test]
    fn edges_that_cross_within_the_target_are_drawn_as_touching() {
        // By the boundary's own polygon, whose flap counts against it.
        let truth = |under: f64| {
            let heights = (1..=25).map(|i| 1.0 - f64::from(i) / 32.0);
            (0.5 + heights.sum::<f64>() + 0.01 - 4.0 * under + 0.001) / 32.0 * 4.0
        };
        for under in [1e-7, 1e-4, 2e-3] {
            let area = strip(under).unwrap();
            assert!((area - truth(under)).abs() < 1e-6, "{under}: {area}");
        }
        let refused = strip(0.5).unwrap_err();
        assert!(refused.detail.contains("crosses itself"), "{refused:?}");
    }

    /// The middle and the quarters of a line eight times round a tube are in one
    /// line along its axis.
    #[test]
    fn a_line_many_times_round_is_cut_by_its_turns() {
        let carrier = Tube {
            ring: 0.0,
            radius: 4.0,
        };
        for turns in [1.0, 4.0, 8.0, 12.0, 64.0] {
            let ends = [[0.0, 0.0], [turns * TAU, 10.0]];
            let options = PreviewOptions::default();
            let places = seam_places(&carrier, ends, &options, &mut Decider::default()).unwrap();
            assert!(
                places.len() as f64 > turns * 16.0,
                "{turns}: {}",
                places.len()
            );
        }
    }

    /// The ends and the middle of a cell of eight whole turns are in one line, and it
    /// is no flat cell.
    #[test]
    fn a_cell_many_times_round_is_cut_by_its_turns() {
        let carrier = Tube {
            ring: 20.0,
            radius: 4.0,
        };
        for turns in [1.0, 4.0, 8.0, 12.0, 32.0] {
            let [low, high] = [[0.0, 0.0], [turns * TAU, TAU]];
            let corners = [low, [high[0], low[1]], high, [low[0], high[1]], low];
            let loops = [corners.map(|uv| Node { uv, mesh: 0 }).to_vec()];
            let mut cdt = Cdt::new();
            seed_rectangles(
                &carrier,
                [low, high],
                &loops,
                (&mut cdt, &mut []),
                &mut Drawing::default(),
                &PreviewOptions::default(),
                &mut Decider::default(),
            )
            .unwrap();
            // Those on the boundary are not its to seed.
            let columns: std::collections::BTreeSet<u64> =
                cdt.vertices().map(|v| v.data().uv[0].to_bits()).collect();
            assert!(
                columns.len() as f64 > turns * 8.0,
                "{turns}: {}",
                columns.len()
            );
        }
    }

    /// Four triangles on one side, two each way, close a face whose boundary was cut
    /// and no other.
    #[test]
    fn sides_run_twice_each_way_cancel_where_the_boundary_was_cut() {
        let triangle = |vertices| Triangle { vertices, face: 0 };
        let mesh = Drawing {
            positions: vec![[0.0; 3]; 6],
            triangles: [[0, 1, 2], [1, 0, 3], [0, 1, 4], [1, 0, 5]]
                .map(triangle)
                .into(),
            ..Drawing::default()
        };
        let borders = [vec![1, 2, 0, 3, 1], vec![1, 4, 0, 5, 1]];
        let dec = &mut Decider::default();
        let (against, border) = covered_once((&borders, true), 0, &mesh, dec).unwrap();
        assert!(!against && border.len() == 8);
        assert!(covered_once((&borders, false), 0, &mesh, dec).is_err());
        // A side that is run more often one way than back is still a gap.
        let mut open = mesh;
        open.triangles.pop();
        assert!(covered_once((&borders, true), 0, &open, dec).is_err());
    }
}
