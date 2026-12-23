//! Exact source repairs tried only after a body's strict build refuses.
//!
//! Each repair rewrites the retained definition of one body, never the source
//! bytes, and the strict builder then checks the result as it checks any
//! source. If that retry refuses, the previous admission outcome stands.
//!
//! The repairs follow the import notes of SolidCraft's solidcore reader
//! (Apache-2.0); the code here is Catallax's own.

use std::borrow::Cow;
use std::collections::{BTreeMap, BTreeSet};

use catallax_numbers::{Decider, MPoly, Outcome, Rational, Refusal, Sign, UPoly};
use catallax_shapes::spline_tools::RationalSplineSurface;
use serde::Serialize;

use crate::{Face, FaceLoop, OrientedEdge, StepFile, Surface, Vertex};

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
    /// A declared surface shell with a boundary, checked as an open sheet.
    OpenedSheet {
        /// Source shell whose closure declaration did not match its uses.
        shell: String,
    },
    /// A face outside the manifold core retained as a separate checked surface.
    SeparatedFace {
        /// Original STEP face.
        face: String,
        /// Name of the emitted surface body.
        surface: String,
    },
    /// A closed spline chart cut at an existing trim instead of inside the face.
    MovedSeam {
        /// STEP face whose chart changed.
        face: String,
        /// Parameter direction, zero for u and one for v.
        axis: usize,
        /// Parameter of the new cut on the original chart.
        knot: String,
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
    if let [model] = file.surface_models.as_mut_slice()
        && file.solids.is_empty()
    {
        for shell in model.shells.iter_mut().filter(|s| s.closed) {
            let mut uses = BTreeMap::new();
            for edge in shell
                .faces
                .iter()
                .flat_map(|f| &f.loops)
                .flat_map(|l| &l.edges)
            {
                dec.charge_work(1)?;
                *uses.entry(&edge.edge).or_insert(0usize) += 1;
            }
            if uses.values().any(|&n| n == 1) && uses.values().all(|&n| n <= 2) {
                shell.closed = false;
                repairs.push(SourceRepair::OpenedSheet {
                    shell: shell.name.clone(),
                });
            }
        }
        return Ok((!repairs.is_empty()).then_some((file, repairs)));
    }
    let [solid] = file.solids.as_mut_slice() else {
        return Ok(None);
    };
    for face in &mut solid.faces {
        dec.charge_work(1)?;
        if let Some(repair) = join_touching_loops(face, dec)? {
            repairs.push(repair);
        }
        repairs.extend(extend_patch(face, dec)?);
    }
    Ok((!repairs.is_empty()).then_some((file, repairs)))
}

/// Peel faces forced out of any closed subset by a singly used edge.
/// Never choose between alternative owners of an overused edge. The
/// ordinary builder still has to check the core and every separated face.
pub(super) fn manifold_part(
    file: &StepFile,
    dec: &mut Decider,
) -> Result<Option<StepFile>, Refusal> {
    let [solid] = file.solids.as_slice() else {
        return Ok(None);
    };
    if !file.surface_models.is_empty() {
        return Ok(None);
    }
    let edges = |i: usize| solid.faces[i].loops.iter().flat_map(|l| &l.edges);
    let mut uses = BTreeMap::<&str, (usize, usize)>::new();
    for i in 0..solid.faces.len() {
        for edge in edges(i) {
            dec.charge_work(1)?;
            // XOR cancels removed owners, leaving the index of a sole use.
            let (count, owner) = uses.entry(&edge.edge).or_default();
            *count += 1;
            *owner ^= i;
        }
    }
    let mut queue: Vec<_> = uses
        .values()
        .filter_map(|&(n, i)| (n == 1).then_some(i))
        .collect();
    if queue.is_empty() {
        return Ok(None);
    }
    let mut peeled = vec![false; solid.faces.len()];
    while let Some(i) = queue.pop() {
        if std::mem::replace(&mut peeled[i], true) {
            continue;
        }
        for edge in edges(i) {
            dec.charge_work(1)?;
            let (count, owner) = uses.get_mut(edge.edge.as_str()).expect("indexed use");
            *count -= 1;
            *owner ^= i;
            if *count == 1 {
                queue.push(*owner);
            }
        }
    }
    if peeled.iter().all(|p| *p) || uses.values().any(|&(n, _)| n > 2) {
        return Ok(None);
    }
    let mut core = crate::Solid {
        name: solid.name.clone(),
        faces: Vec::new(),
        voids: Vec::new(),
    };
    let mut surfaces = Vec::new();
    for (face, outside) in solid.faces.iter().zip(peeled) {
        if outside {
            let name = format!("{} surface {}", solid.name, face.name);
            surfaces.push(crate::SurfaceModel {
                name: name.clone(),
                shells: vec![crate::SurfaceShell {
                    name,
                    closed: false,
                    faces: vec![face.clone()],
                }],
            });
        } else {
            core.faces.push(face.clone());
        }
    }
    Ok(Some(StepFile {
        mm_per_unit: file.mm_per_unit.clone(),
        solids: vec![core],
        surface_models: surfaces,
    }))
}

/// Retry only a chart whose old seam meets both rims inside the face.
/// Rotating a clamped net at a full-multiplicity internal knot preserves
/// every polynomial span, including its length and homogeneous weights.
pub(super) fn move_seams(
    file: &mut StepFile,
    dec: &mut Decider,
) -> Result<Vec<SourceRepair>, Refusal> {
    let mut changes = Vec::new();
    let [solid] = file.solids.as_mut_slice() else {
        return Ok(changes);
    };
    for face in &mut solid.faces {
        let Surface::BSpline(patch) = &mut face.surface else {
            continue;
        };
        let [boundary] = face.loops.as_slice() else {
            continue;
        };
        for axis in 0..2 {
            if patch.closed[axis] != Some(true) {
                continue;
            }
            if let Some((surface, knot)) = rotate(&patch.geometry, axis, boundary, dec)? {
                patch.geometry = surface;
                changes.push(SourceRepair::MovedSeam {
                    face: face.name.clone(),
                    axis,
                    knot,
                });
            }
        }
    }
    Ok(changes)
}

fn rotate(
    surface: &RationalSplineSurface,
    axis: usize,
    boundary: &FaceLoop,
    dec: &mut Decider,
) -> Result<Option<(RationalSplineSurface, String)>, Refusal> {
    let count = surface.control_count();
    let along = count[axis];
    let across = count[1 - axis];
    let degree = surface.degrees()[axis];
    let knots = surface.knots()[axis];
    let [lo, hi] = surface.domain()[axis];
    if degree == 0 || &knots[0] != lo || knots.last() != Some(hi) {
        return Ok(None);
    }
    let index = |i: usize, j: usize| {
        if axis == 0 {
            i * across + j
        } else {
            j * along + i
        }
    };
    let controls = surface.controls();
    let weights = surface.weights();
    dec.charge_work((across + knots.len() + boundary.edges.len()) as u64)?;
    if (0..across).any(|j| {
        let (a, b) = (index(0, j), index(along - 1, j));
        controls[a] != controls[b] || weights[a] != weights[b]
    }) {
        return Ok(None);
    }
    let ends = |i| [&controls[index(i, 0)], &controls[index(i, across - 1)]];
    let bridges = |i| {
        let [a, b] = ends(i);
        boundary.edges.iter().any(|e| {
            (&e.start.point == a && &e.end.point == b) || (&e.start.point == b && &e.end.point == a)
        })
    };
    if bridges(0)
        || !ends(0).iter().all(|p| {
            boundary
                .edges
                .iter()
                .any(|e| &e.start.point == *p || &e.end.point == *p)
        })
    {
        return Ok(None);
    }
    let mut first = degree + 1;
    while first < along {
        let cut = &knots[first];
        let after = knots.partition_point(|k| k <= cut);
        let shift = first - 1;
        dec.charge_work(boundary.edges.len() as u64)?;
        if after - first != degree || !bridges(shift) {
            first = after;
            continue;
        }
        dec.charge_work((controls.len() + knots.len()) as u64)?;
        let mut next = Vec::with_capacity(knots.len());
        next.extend(std::iter::repeat_n(lo.clone(), degree + 1));
        next.extend(knots[after..along].iter().map(|k| lo + &(k - cut)));
        next.extend(std::iter::repeat_n(lo + &(hi - cut), degree));
        next.extend(knots[degree + 1..first].iter().map(|k| hi + &(k - cut)));
        next.extend(std::iter::repeat_n(hi.clone(), degree + 1));
        let mut both = [Vec::new(), Vec::new()];
        both[axis] = next;
        both[1 - axis] = surface.knots()[1 - axis].to_vec();
        let mut points = Vec::with_capacity(controls.len());
        let mut mass = Vec::with_capacity(weights.len());
        for u in 0..count[0] {
            for v in 0..count[1] {
                let at = [u, v];
                let old = index((at[axis] + shift) % (along - 1), at[1 - axis]);
                points.push(controls[old].clone());
                mass.push(weights[old].clone());
            }
        }
        let moved = RationalSplineSurface::new(surface.degrees(), both, count, points, mass, dec)?;
        return Ok(Some((moved, cut.to_string())));
    }
    Ok(None)
}

fn start(edge: &OrientedEdge) -> &Vertex {
    if edge.forward { &edge.start } else { &edge.end }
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
    let mut passes: BTreeMap<&[Rational; 3], Vec<(usize, usize)>> = BTreeMap::new();
    for (w, uses) in walks.iter().enumerate() {
        for (k, edge) in uses.iter().enumerate() {
            passes.entry(&start(edge).point).or_default().push((w, k));
        }
    }
    let mut parent: Vec<usize> = (0..walks.len()).collect();
    let mut partner = BTreeMap::new();
    let mut touched = BTreeSet::new();
    for at in passes.values() {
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
        for (w, k) in [a, b] {
            touched.insert(start(&walks[w][k]).name.clone());
        }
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
        let Some(first) = uses
            .iter()
            .position(|edge| passes[&start(edge).point].len() == 1)
        else {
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
        vertices: touched.into_iter().collect(),
    }))
}

type Homogeneous = [Rational; 4];

/// A patch's control lines along one direction, one per index across, in
/// weighted coordinates.
fn lines(
    surface: &RationalSplineSurface,
    direction: usize,
    dec: &mut Decider,
) -> Result<Vec<Vec<Homogeneous>>, Refusal> {
    let [nu, nv] = surface.control_count();
    dec.charge_work(surface.controls().len() as u64)?;
    let point = |iu: usize, iv: usize| {
        let i = iu * nv + iv;
        let w = &surface.weights()[i];
        let [x, y, z] = &surface.controls()[i];
        [x * w, y * w, z * w, w.clone()]
    };
    Ok(if direction == 0 {
        (0..nv)
            .map(|iv| (0..nu).map(|iu| point(iu, iv)).collect())
            .collect()
    } else {
        (0..nu)
            .map(|iu| (0..nv).map(|iv| point(iu, iv)).collect())
            .collect()
    })
}

/// The patch with these control lines along `direction` and these knots
/// there, or `None` where a weight is not positive.
fn from_lines(
    template: &RationalSplineSurface,
    direction: usize,
    lines: &[Vec<Homogeneous>],
    knots: Vec<Rational>,
    dec: &mut Decider,
) -> Result<Option<RationalSplineSurface>, Refusal> {
    let along = lines[0].len();
    let across = lines.len();
    dec.charge_work((along * across + template.knots()[1 - direction].len() + knots.len()) as u64)?;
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
    let mut all = [Vec::new(), Vec::new()];
    all[direction] = knots;
    all[1 - direction] = template.knots()[1 - direction].to_vec();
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

fn power_coefficients(
    line: &[Homogeneous],
    dec: &mut Decider,
) -> Result<Vec<Homogeneous>, Refusal> {
    dec.charge_work(line.len() as u64)?;
    let mut differences = line.to_vec();
    let degree = line.len() - 1;
    let mut binomial = Rational::one();
    let mut coefficients = Vec::with_capacity(line.len());
    for order in 0..=degree {
        let mut coefficient = differences[0].clone();
        for term in &mut coefficient {
            *term = dec.exact_mul(term, &binomial)?;
        }
        coefficients.push(coefficient);
        if order == degree {
            break;
        }
        for i in 0..degree - order {
            for k in 0..4 {
                differences[i][k] = dec.exact_sub(&differences[i + 1][k], &differences[i][k])?;
            }
        }
        let numerator = dec.exact_mul(&binomial, &Rational::from((degree - order) as i64))?;
        binomial = dec.exact_div(&numerator, &Rational::from((order + 1) as i64))?;
    }
    Ok(coefficients)
}

fn corner_equation(
    coefficients: &[Homogeneous],
    target: &[Rational; 3],
    dec: &mut Decider,
) -> Result<Option<UPoly>, Refusal> {
    let mut equation = None;
    for (k, coordinate) in target.iter().enumerate() {
        let mut terms = Vec::with_capacity(coefficients.len());
        for term in coefficients {
            let weighted = dec.exact_mul(coordinate, &term[3])?;
            terms.push(dec.exact_sub(&term[k], &weighted)?);
        }
        let candidate = UPoly::new(terms);
        if !candidate.is_zero()
            && equation
                .as_ref()
                .is_none_or(|p: &UPoly| candidate.degree() < p.degree())
        {
            equation = Some(candidate);
        }
    }
    Ok(equation)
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
    if line.len() < 2 {
        return Ok(None);
    }
    let coefficients = power_coefficients(line, dec)?;
    for target in targets {
        let Some(equation) = corner_equation(&coefficients, target, dec)? else {
            continue;
        };
        let mut roots = match dec.real_roots(&equation) {
            Outcome::Proven(roots) => roots,
            Outcome::Refused(refusal) => return Err(refusal),
            Outcome::NotExact(error) => return Err(error.into()),
            Outcome::ProvenCoincident(_) => continue,
        };
        if !high {
            roots.reverse();
        }
        for root in roots {
            let Some(s) = root.value.as_rational() else {
                continue;
            };
            let past = if high { s - &Rational::one() } else { -s };
            if past.sign() != Sign::Positive || &past > limit {
                continue;
            }
            dec.charge_work((line.len() * line.len()) as u64)?;
            let grown = continued(line, s, high);
            let end = if high {
                &grown[grown.len() - 1]
            } else {
                &grown[0]
            };
            if end[3].sign() == Sign::Positive && (0..3).all(|k| end[k] == &target[k] * &end[3]) {
                return Ok(Some(s.clone()));
            }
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
    let mut surface = extract(&spline.geometry, spline.geometry.domain(), dec)?;
    if corners_match(&surface, &corners) {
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
        let Some((extended, share)) = extend_side(
            &surface,
            side,
            &original_span,
            Target::Corners(&corners),
            dec,
        )?
        else {
            continue;
        };
        surface = Cow::Owned(extended);
        repairs.push(SourceRepair::ExtendedPatch {
            face: face.name.clone(),
            side,
            share_of_end_span: share.to_string(),
        });
    }
    if !repairs.is_empty() {
        spline.geometry = surface.into_owned();
    } else if corners.len() == 4 && !spline.closed.contains(&Some(true)) {
        // No boundary line reaches a corner when both parameters moved.
        // A failed projection must not spend the fallback admission's budget.
        let attempt = catallax_numbers::capped_attempt(|| {
            // A high-degree resultant can dominate an entire import even
            // when the source has no rectangular continuation.
            catallax_numbers::cap_attempt(1_000_000);
            joint_extension(&surface, &face.name, &corners, dec)?
                .ok_or_else(|| Refusal::new("import.no-joint-extension", "no matching rectangle"))
        });
        dec.check_deadline()?;
        if let Ok((extended, changes)) = attempt {
            spline.geometry = extended;
            return Ok(changes);
        }
    }
    Ok(repairs)
}

fn corners_match(surface: &RationalSplineSurface, corners: &[[Rational; 3]]) -> bool {
    let [nu, nv] = surface.control_count();
    [0, (nu - 1) * nv, nu * nv - 1, nv - 1]
        .iter()
        .all(|&i| corners.contains(&surface.controls()[i]))
}

enum Target<'a> {
    Corners(&'a [[Rational; 3]]),
    Parameter(&'a Rational),
}

/// At a low-v corner, eliminate v from X(u,v) - point * W(u,v).
/// Any nonzero projection contains every possible u. Extraneous roots
/// are harmless: both v ends and all four Cartesian corners must agree.
fn projected_u(
    surface: &RationalSplineSurface,
    side: PatchSide,
    corners: &[[Rational; 3]],
    dec: &mut Decider,
) -> Result<BTreeSet<Rational>, Refusal> {
    let [a, b] = end_span(surface, side);
    let patch = extract(surface, [[a, b], end_span(surface, PatchSide::VMin)], dec)?;
    let mut rows = lines(&patch, 1, dec)?;
    // Measure both coordinates inward from this corner. In the allowed
    // extension strip both local parameters are in [-1/20, 0].
    if side.high() {
        rows.reverse();
    }
    for row in &mut rows {
        *row = power_coefficients(row, dec)?;
    }
    let mut coefficients = Vec::with_capacity(patch.controls().len());
    for j in 0..rows[0].len() {
        let column: Vec<_> = rows.iter().map(|r| r[j].clone()).collect();
        for (i, term) in power_coefficients(&column, dec)?.into_iter().enumerate() {
            coefficients.push((vec![i as u32, j as u32], term));
        }
    }
    let mut candidates = BTreeSet::new();
    let limit = Rational::one() / Rational::from(MAX_SHARE_DENOMINATOR);
    let [du, dv] = patch.degrees();
    let mut bounds = Vec::with_capacity(du + dv + 1);
    bounds.push(Rational::one());
    for i in 0..du + dv {
        bounds.push(dec.exact_mul(&bounds[i], &limit)?);
    }
    'corner: for corner in corners {
        let mut equations = Vec::new();
        for (k, coordinate) in corner.iter().enumerate() {
            let mut terms = Vec::with_capacity(coefficients.len());
            let mut variation = Rational::zero();
            for (powers, h) in &coefficients {
                let weighted = dec.exact_mul(coordinate, &h[3])?;
                let term = dec.exact_sub(&h[k], &weighted)?;
                let degree = (powers[0] + powers[1]) as usize;
                if degree != 0 {
                    let bound = dec.exact_mul(&term.abs(), &bounds[degree])?;
                    variation = dec.exact_add(&variation, &bound)?;
                }
                terms.push((powers.clone(), term));
            }
            // A single coordinate separated from zero excludes this corner
            // before elimination, without dividing by the patch weight.
            if terms[0].1.abs() > variation {
                continue 'corner;
            }
            let equation = MPoly::from_terms(2, terms);
            if !equation.is_zero() {
                equations.push(equation);
            }
        }
        equations.sort_by_key(|p| p.degree_in(1));
        let Some(first) = equations.first() else {
            continue;
        };
        let mut projection = first.to_upoly_budgeted(0, dec)?;
        for other in &equations[1..] {
            if projection.is_some() {
                break;
            }
            let result = dec.rational_resultant(first, other, 1)?;
            if !result.is_zero() {
                projection = result.to_upoly_budgeted(0, dec)?;
            }
        }
        let Some(projection) = projection else {
            continue;
        };
        let roots = match dec.real_roots(&projection) {
            Outcome::Proven(roots) => roots,
            Outcome::Refused(refusal) => return Err(refusal),
            Outcome::NotExact(error) => return Err(error.into()),
            Outcome::ProvenCoincident(_) => continue,
        };
        for root in roots {
            let Some(s) = root.value.as_rational() else {
                continue;
            };
            let past = -s;
            if past.sign() != Sign::Negative && past <= limit {
                let offset = s * &(b - a);
                candidates.insert(if side.high() {
                    b - &offset
                } else {
                    a + &offset
                });
            }
        }
    }
    Ok(candidates)
}

fn joint_extension(
    surface: &RationalSplineSurface,
    face: &str,
    corners: &[[Rational; 3]],
    dec: &mut Decider,
) -> Result<Option<(RationalSplineSurface, Vec<SourceRepair>)>, Refusal> {
    use PatchSide::*;
    let left = projected_u(surface, UMin, corners, dec)?;
    if left.is_empty() {
        return Ok(None);
    }
    let right = projected_u(surface, UMax, corners, dec)?;
    let sides = [UMin, UMax, VMin, VMax];
    let spans = sides.map(|side| {
        let [lo, hi] = end_span(surface, side);
        hi - lo
    });
    for lo in &left {
        'pair: for hi in &right {
            let mut candidate = Cow::Borrowed(surface);
            let mut changes = Vec::new();
            for (i, side) in sides.into_iter().enumerate() {
                let target = if i < 2 {
                    let end = [lo, hi][i];
                    if end == surface.domain()[0][i] {
                        continue;
                    }
                    Target::Parameter(end)
                } else {
                    Target::Corners(corners)
                };
                let Some((next, share)) = extend_side(&candidate, side, &spans[i], target, dec)?
                else {
                    if i < 2 {
                        continue 'pair;
                    }
                    continue;
                };
                changes.push(SourceRepair::ExtendedPatch {
                    face: face.to_owned(),
                    side,
                    share_of_end_span: share.to_string(),
                });
                candidate = Cow::Owned(next);
            }
            if !changes.is_empty() && corners_match(&candidate, corners) {
                return Ok(Some((candidate.into_owned(), changes)));
            }
        }
    }
    Ok(None)
}

/// Extraction visits every input control, scans both knot vectors on
/// each line and blends a triangle at each end missing multiplicity.
fn extract<'a>(
    surface: &'a RationalSplineSurface,
    domain: [[&Rational; 2]; 2],
    dec: &mut Decider,
) -> Result<Cow<'a, RationalSplineSurface>, Refusal> {
    let knots = surface.knots();
    if (0..2).all(|axis| {
        knots[axis].first() == Some(domain[axis][0]) && knots[axis].last() == Some(domain[axis][1])
    }) {
        return Ok(Cow::Borrowed(surface));
    }
    dec.charge_work(2 * surface.controls().len() as u64)?;
    for axis in 0..2 {
        let across = surface.control_count()[1 - axis] as u64;
        let row = knots[axis];
        dec.charge_work(2 * across * row.len() as u64)?;
        for end in domain[axis] {
            let multiplicity = row.partition_point(|k| k <= end) - row.partition_point(|k| k < end);
            let missing = surface.degrees()[axis].saturating_sub(multiplicity) as u64;
            dec.charge_work(across * missing * (missing + 1) / 2)?;
        }
    }
    surface.extracted(domain, dec).map(Cow::Owned)
}

fn sub_patch<'a>(
    surface: &'a RationalSplineSurface,
    direction: usize,
    bounds: [&Rational; 2],
    dec: &mut Decider,
) -> Result<Cow<'a, RationalSplineSurface>, Refusal> {
    let mut domain = surface.domain();
    domain[direction] = bounds;
    extract(surface, domain, dec)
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
    target: Target<'_>,
    dec: &mut Decider,
) -> Result<Option<(RationalSplineSurface, Rational)>, Refusal> {
    let direction = side.direction();
    let high = side.high();
    let degree = surface.degrees()[direction];
    let [lo, hi] = surface.domain()[direction];
    let [a, b] = end_span(surface, side);
    let span = sub_patch(surface, direction, [a, b], dec)?;
    let span_lines = lines(&span, direction, dec)?;
    if span_lines.is_empty() || span_lines[0].len() != degree + 1 {
        return Ok(None);
    }
    // Both boundary lines across must reach a face corner at the same parameter.
    let length = b - a;
    let limit = original_span / &(&length * &Rational::from(MAX_SHARE_DENOMINATOR));
    let s = match target {
        Target::Parameter(end) => &(end - a) / &length,
        Target::Corners(corners) => {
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
            s
        }
    };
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
        let rest_lines = lines(&rest, direction, dec)?;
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
