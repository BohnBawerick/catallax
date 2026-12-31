//! The view of a body that is not exact, whose outlines no exact construction gives: one
//! with stored tolerances, or with faces known by their parameters alone. It is taken from the
//! body's display mesh in binary64, as OpenCASCADE's `HLRBRep_PolyAlgo` draws from a
//! triangulation. Contours run where the surface normal turns across the view, edges are
//! the mesh's own, and a piece is hidden where a triangle lies between it and the viewer.
//! The answer carries [`VIEW_SAMPLED_MARK`] with the chord it was sampled to. Nothing is
//! proved.

use std::collections::{BTreeMap, HashMap};

use catallax_mesh::{PreviewOmission, PreviewOptions, preview_body};
use catallax_numbers::{Answer, BoundKind, Decider, Mark, MarkLog, Rational, Real, Refusal};
use catallax_shapes::{BSplineCurve, Curve, Line, Point3, PointDef, RVector3, Surface, Vector3};
use catallax_topology::{BodyId, EdgeId, FaceId, Model, Sense};

use super::super::parts::{DrawingPlacement, PartDefinition, PartInstance, edge_faces};
use super::assembly::{AssemblyStroke, AssemblyView, InstanceView};
use super::{HiddenLineView, StrokeSource, UnsupportedFace, ViewStroke, Visibility};

/// Code of the mark a [`HiddenLineView`] carries when it was sampled from the body's
/// display mesh. Its bound is the chord it was sampled to, not a proof.
pub const VIEW_SAMPLED_MARK: &str = "app.view-sampled";

/// The chord as a share of the body's size.
const CHORD: f64 = 1e-3;
/// How many pieces the body's size is cut into where visibility is asked.
const STEPS: f64 = 200.0;

type V = [f64; 3];

fn sub(a: V, b: V) -> V {
    std::array::from_fn(|i| a[i] - b[i])
}
fn add(a: V, b: V) -> V {
    std::array::from_fn(|i| a[i] + b[i])
}
fn times(a: V, s: f64) -> V {
    a.map(|x| x * s)
}
fn dot(a: V, b: V) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn cross(a: V, b: V) -> V {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
fn unit(a: V) -> V {
    let long = dot(a, a).sqrt();
    if long > 0.0 {
        times(a, 1.0 / long)
    } else {
        [0.0; 3]
    }
}
fn far(a: V, b: V) -> f64 {
    let d = sub(a, b);
    dot(d, d).sqrt()
}

/// Whether the body is drawn from its mesh: one that is not exact. It has stored
/// tolerances, or a face that is known by its parameters alone.
pub(super) fn serves(model: &Model, body: BodyId) -> bool {
    model.largest_tolerance(body).is_some()
        || model.faces_of_body(body).into_iter().any(|face| {
            matches!(
                model.geom().surface(model.face(face).surface),
                Surface::Charted(_)
            )
        })
}

/// A polyline to draw: its points, and at each the way out of the body there.
struct Run {
    source: StrokeSource,
    points: Vec<(V, V)>,
    smooth: bool,
    seam: bool,
}

/// The triangles as they lie on the sheet, by the cells they cover.
struct Sheet {
    u: V,
    v: V,
    d: V,
    low: [f64; 2],
    cell: f64,
    cells: HashMap<(i64, i64), Vec<usize>>,
    flat: Vec<[V; 3]>,
    /// The part each triangle is of.
    owner: Vec<usize>,
}

impl Sheet {
    fn new(d: V, positions: &[V], triangles: &[[usize; 3]], owner: Vec<usize>, size: f64) -> Self {
        let other = if d[2].abs() < 0.9 {
            [0.0, 0.0, 1.0]
        } else {
            [1.0, 0.0, 0.0]
        };
        let u = unit(cross(other, d));
        let v = cross(d, u);
        let at = |p: V| [dot(p, u), dot(p, v), dot(p, d)];
        let flat: Vec<[V; 3]> = triangles
            .iter()
            .map(|t| t.map(|i| at(positions[i])))
            .collect();
        let mut low = [f64::INFINITY; 2];
        for p in flat.iter().flatten() {
            low = [low[0].min(p[0]), low[1].min(p[1])];
        }
        let cell =
            (size / (triangles.len() as f64).sqrt().clamp(8.0, 512.0)).max(f64::MIN_POSITIVE);
        let mut cells: HashMap<(i64, i64), Vec<usize>> = HashMap::new();
        for (k, t) in flat.iter().enumerate() {
            let span = |axis: usize| {
                let least = t.iter().map(|p| p[axis]).fold(f64::INFINITY, f64::min);
                let most = t.iter().map(|p| p[axis]).fold(f64::NEG_INFINITY, f64::max);
                [least, most].map(|x| ((x - low[axis]) / cell) as i64)
            };
            let [across, up] = [span(0), span(1)];
            for i in across[0]..=across[1] {
                for j in up[0]..=up[1] {
                    cells.entry((i, j)).or_default().push(k);
                }
            }
        }
        Self {
            u,
            v,
            d,
            low,
            cell,
            cells,
            flat,
            owner,
        }
    }

    /// Whether a triangle of a part that `of` takes lies between `p` and the viewer by more
    /// than `clear`.
    fn covered(&self, p: V, clear: f64, of: impl Fn(usize) -> bool) -> bool {
        let [x, y, z] = [dot(p, self.u), dot(p, self.v), dot(p, self.d)];
        let key = (
            ((x - self.low[0]) / self.cell) as i64,
            ((y - self.low[1]) / self.cell) as i64,
        );
        self.cells.get(&key).is_some_and(|near| {
            near.iter().filter(|&&k| of(self.owner[k])).any(|&k| {
                let [a, b, c] = self.flat[k];
                let area = (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]);
                if area == 0.0 {
                    return false;
                }
                let s = ((x - a[0]) * (c[1] - a[1]) - (y - a[1]) * (c[0] - a[0])) / area;
                let t = ((b[0] - a[0]) * (y - a[1]) - (b[1] - a[1]) * (x - a[0])) / area;
                s >= -1e-9
                    && t >= -1e-9
                    && s + t <= 1.0 + 1e-9
                    && a[2] + s * (b[2] - a[2]) + t * (c[2] - a[2]) > z + clear
            })
        })
    }
}

fn exact(p: V) -> Result<Point3, Refusal> {
    let value = |x: f64| {
        Rational::from_f64_exact(x)
            .map(Real::from_rational)
            .ok_or_else(|| Refusal::new("app.view-curve", "a sampled point is not a number"))
    };
    Ok(Point3::new(value(p[0])?, value(p[1])?, value(p[2])?))
}

/// A body's display mesh and the lines it may be drawn with, all in its own coordinates.
struct Skin {
    positions: Vec<V>,
    triangles: Vec<[usize; 3]>,
    runs: Vec<Run>,
    unsupported: Vec<UnsupportedFace>,
    size: f64,
    /// How far the mesh and the body may be apart, twice over.
    off: f64,
}

/// The view of `body` from the side that `direction` points to.
pub(super) fn view(
    model: &Model,
    body: BodyId,
    direction: &RVector3,
    dec: &mut Decider,
) -> Result<Answer<HiddenLineView>, Refusal> {
    let d = along(direction);
    let mut marks = model.body(body).marks.clone();
    let skin = skin(model, body, d, dec)?;
    let owner = vec![0; skin.triangles.len()];
    let sheet = Sheet::new(d, &skin.positions, &skin.triangles, owner, skin.size);
    let mut scratch = model.clone();
    let covered = |_: V, off: V| sheet.covered(off, 1e-9 * skin.size, |_| true);
    let strokes = strokes(model, &skin, &covered, &mut scratch, dec)?;
    marks.push(mark(skin.off)?);
    Ok(Answer::with_marks(
        HiddenLineView {
            model: scratch,
            strokes,
            unsupported: skin.unsupported,
        },
        marks,
    ))
}

fn along(direction: &RVector3) -> V {
    unit([&direction.x, &direction.y, &direction.z].map(Rational::to_f64_nearest))
}

fn mark(off: f64) -> Result<Mark, Refusal> {
    let bound = Rational::from_f64_exact(off)
        .ok_or_else(|| Refusal::new("app.view-curve", "the chord is not a number"))?;
    Ok(Mark::new(
        VIEW_SAMPLED_MARK,
        BoundKind::Distance,
        bound,
        "outlines, edges and visibility sampled from the display mesh, not proved",
    ))
}

/// The view of several placed parts, each instance sampled by itself and hidden by all.
pub(super) fn assembly(
    definitions: &[PartDefinition],
    instances: &[PartInstance],
    direction: &RVector3,
    dec: &mut Decider,
) -> Result<Answer<AssemblyView>, Refusal> {
    let d = along(direction);
    let mut marks = MarkLog::new();
    let mut skins = Vec::with_capacity(instances.len());
    let mut positions: Vec<V> = Vec::new();
    let mut triangles: Vec<[usize; 3]> = Vec::new();
    let mut owner = Vec::new();
    for (k, instance) in instances.iter().enumerate() {
        let definition = definitions[instance.definition];
        let placement = DrawingPlacement::new(&instance.placement, dec)?;
        let m = placement.matrix;
        // The view's direction as the part sees it.
        let own: V = std::array::from_fn(|c| (0..3).map(|r| m[r][c] * d[r]).sum());
        let skin = skin(definition.model, definition.body, own, dec)?;
        let first = positions.len();
        positions.extend(skin.positions.iter().map(|&p| placed(&placement, p)));
        triangles.extend(skin.triangles.iter().map(|t| t.map(|i| i + first)));
        owner.extend(std::iter::repeat_n(k, skin.triangles.len()));
        marks.extend(&definition.model.body(definition.body).marks);
        skins.push((placement, skin));
    }
    let mut bounds = [[f64::INFINITY; 3], [f64::NEG_INFINITY; 3]];
    for p in &positions {
        for i in 0..3 {
            bounds[0][i] = bounds[0][i].min(p[i]);
            bounds[1][i] = bounds[1][i].max(p[i]);
        }
    }
    let size = far(bounds[0], bounds[1]);
    let widest = skins.iter().map(|(_, skin)| skin.off).fold(0.0, f64::max);
    let sheet = Sheet::new(d, &positions, &triangles, owner, size);
    let mut views = Vec::with_capacity(instances.len());
    let mut shown = Vec::with_capacity(instances.len());
    let mut all = Vec::new();
    for (k, (instance, (placement, skin))) in instances.iter().zip(&skins).enumerate() {
        let definition = definitions[instance.definition];
        let mut scratch = definition.model.clone();
        let clear = 1e-9 * size;
        // Its own part is asked from just off its surface. Another is asked from the
        // surface itself and must be clearly nearer, so that two parts that touch do not
        // hide the line where they meet.
        let alone = |_: V, off: V| sheet.covered(placed(placement, off), clear, |of| of == k);
        let among = |on: V, off: V| {
            alone(on, off) || sheet.covered(placed(placement, on), widest, |of| of != k)
        };
        let own = strokes(definition.model, skin, &alone, &mut scratch, dec)?;
        for stroke in strokes(definition.model, skin, &among, &mut scratch, dec)? {
            let faces = match stroke.source {
                StrokeSource::Edge(edge) => edge_faces(definition.model, edge).0,
                StrokeSource::Contour(face) => vec![face],
            };
            all.push(AssemblyStroke {
                instance: k,
                faces,
                stroke,
            });
        }
        views.push(HiddenLineView {
            model: scratch,
            strokes: own,
            unsupported: skin.unsupported.clone(),
        });
        shown.push(InstanceView {
            view: k,
            refused: None,
            placement: *placement,
        });
    }
    marks.push(mark(widest)?);
    Ok(Answer::with_marks(
        AssemblyView {
            views,
            instances: shown,
            strokes: all,
        },
        marks,
    ))
}

fn placed(placement: &DrawingPlacement, p: V) -> V {
    std::array::from_fn(|r| dot(placement.matrix[r], p) + placement.translation[r])
}

fn skin(model: &Model, body: BodyId, d: V, dec: &mut Decider) -> Result<Skin, Refusal> {
    // The size sets the chord, so a first mesh is made to learn it.
    let mut options = PreviewOptions {
        chord_tolerance: Rational::one(),
        angular_deviation: Rational::from_ratio(1, 4),
        max_vertices: 1_000_000,
    };
    let coarse = preview_body(model, body, &options, dec)?;
    let mut bounds = [[f64::INFINITY; 3], [f64::NEG_INFINITY; 3]];
    for p in &coarse.positions {
        for i in 0..3 {
            bounds[0][i] = bounds[0][i].min(p[i]);
            bounds[1][i] = bounds[1][i].max(p[i]);
        }
    }
    let size = far(bounds[0], bounds[1]);
    if !size.is_finite() || size <= 0.0 {
        return Err(Refusal::new(
            "app.view-solid",
            "the body has nothing to draw",
        ));
    }
    let chord = size * CHORD;
    options.chord_tolerance = Rational::from_f64_exact(chord)
        .ok_or_else(|| Refusal::new("app.view-curve", "the chord is not a number"))?;
    options.angular_deviation = Rational::from_ratio(3, 20);
    let mesh = preview_body(model, body, &options, dec)?;
    let unsupported: Vec<UnsupportedFace> = mesh
        .omitted
        .iter()
        .filter_map(|left| match left {
            PreviewOmission::Face { face, reason } => Some(UnsupportedFace {
                face: *face,
                refusal: reason.clone(),
            }),
            PreviewOmission::Edge { .. } => None,
        })
        .collect();
    let positions = &mesh.positions;
    let triangles: Vec<[usize; 3]> = mesh.triangles.iter().map(|t| t.vertices).collect();
    dec.charge_work(triangles.len() as u64 + 1)?;

    // Vertices at one place count as one.
    let mut places: HashMap<[i64; 3], usize> = HashMap::new();
    let weld: Vec<usize> = positions
        .iter()
        .map(|p| {
            let key = p.map(|x| (x / (size * 1e-9)).round() as i64);
            let next = places.len();
            *places.entry(key).or_insert(next)
        })
        .collect();
    let mut normals: HashMap<(FaceId, usize), V> = HashMap::new();
    let mut sides: HashMap<(usize, usize), Vec<usize>> = HashMap::new();
    for (k, t) in mesh.triangles.iter().enumerate() {
        let [a, b, c] = t.vertices.map(|i| positions[i]);
        let normal = cross(sub(b, a), sub(c, a));
        for i in 0..3 {
            let [from, to] = [t.vertices[i], t.vertices[(i + 1) % 3]].map(|v| weld[v]);
            let sum = normals.entry((t.face, from)).or_default();
            *sum = add(*sum, normal);
            sides
                .entry((from.min(to), from.max(to)))
                .or_default()
                .push(k);
        }
    }

    let mut runs = Vec::new();
    // Contours: across each triangle whose corners face both ways, from one side to the
    // other where the normal turns, and joined into lines face by face.
    for range in &mesh.faces {
        let mut crossings: BTreeMap<(usize, usize), (V, V)> = BTreeMap::new();
        let mut segments: Vec<[(usize, usize); 2]> = Vec::new();
        for t in &mesh.triangles[range.triangles.clone()] {
            let normal = t.vertices.map(|i| unit(normals[&(t.face, weld[i])]));
            let lean = normal.map(|n| dot(n, d));
            let front = lean.map(|s| s > -1e-6);
            let mut ends = Vec::new();
            for i in 0..3 {
                let j = (i + 1) % 3;
                if front[i] == front[j] {
                    continue;
                }
                let [from, to] = [weld[t.vertices[i]], weld[t.vertices[j]]];
                let key = (from.min(to), from.max(to));
                let share = (lean[i] / (lean[i] - lean[j])).clamp(0.0, 1.0);
                let [p, q] = [t.vertices[i], t.vertices[j]].map(|v| positions[v]);
                crossings.entry(key).or_insert_with(|| {
                    (
                        add(p, times(sub(q, p), share)),
                        unit(add(normal[i], times(sub(normal[j], normal[i]), share))),
                    )
                });
                ends.push(key);
            }
            if let [a, b] = ends[..] {
                segments.push([a, b]);
            }
        }
        let mut at: BTreeMap<(usize, usize), Vec<usize>> = BTreeMap::new();
        for (k, ends) in segments.iter().enumerate() {
            for end in ends {
                at.entry(*end).or_default().push(k);
            }
        }
        let mut used = vec![false; segments.len()];
        // Lines with an end first, so that each is walked from it.
        let mut order: Vec<usize> = (0..segments.len()).collect();
        order.sort_by_key(|&k| segments[k].iter().all(|end| at[end].len() > 1));
        for first in order {
            if used[first] {
                continue;
            }
            used[first] = true;
            let mut line = segments[first].to_vec();
            if at[&line[0]].len() > 1 && at[&line[1]].len() == 1 {
                line.reverse();
            }
            while let Some(&end) = line.last() {
                let Some(&next) = at[&end].iter().find(|&&k| !used[k]) else {
                    break;
                };
                used[next] = true;
                let [a, b] = segments[next];
                line.push(if a == end { b } else { a });
            }
            runs.push(Run {
                source: StrokeSource::Contour(range.face),
                points: line.iter().map(|key| crossings[key]).collect(),
                smooth: false,
                seam: false,
            });
        }
    }
    // Edges, each cut where it turns between smooth and sharp.
    for edge in &mesh.edges {
        let mut run: Option<Run> = None;
        for pair in edge.vertices.windows(2) {
            let [a, b] = [pair[0], pair[1]];
            let [from, to] = [weld[a], weld[b]];
            let near = sides
                .get(&(from.min(to), from.max(to)))
                .map_or(&[][..], Vec::as_slice);
            let mut out = [0.0; 3];
            let mut faces = Vec::new();
            let mut ways = Vec::new();
            for &k in near {
                let t = &mesh.triangles[k];
                let [p, q, r] = t.vertices.map(|i| positions[i]);
                let way = unit(cross(sub(q, p), sub(r, p)));
                out = add(out, way);
                faces.push(t.face);
                ways.push(way);
            }
            let out = unit(out);
            faces.sort_unstable();
            faces.dedup();
            let flat = ways.len() == 2 && dot(ways[0], ways[1]) > 0.98;
            let outline = ways.len() == 2 && (dot(ways[0], d) > 0.0) != (dot(ways[1], d) > 0.0);
            let seam = faces.len() == 1 && ways.len() == 2;
            let smooth = flat && !outline && !seam;
            match &mut run {
                Some(run) if run.smooth == smooth => run.points.push((positions[b], out)),
                _ => {
                    runs.extend(run.take());
                    run = Some(Run {
                        source: StrokeSource::Edge(edge.edge),
                        points: vec![(positions[a], out), (positions[b], out)],
                        smooth,
                        seam,
                    });
                }
            }
        }
        runs.extend(run);
    }

    let widest = model
        .largest_tolerance(body)
        .map_or(0.0, |own| own.mm().to_f64_nearest());
    Ok(Skin {
        positions: mesh.positions,
        triangles,
        runs,
        unsupported,
        size,
        // Off the surface by more than the mesh and the body may be apart.
        off: 2.0 * chord + widest,
    })
}

/// The runs of a skin cut into visible and hidden strokes. `covered` is asked for a point
/// of a run, both on the surface and just off it.
fn strokes(
    model: &Model,
    skin: &Skin,
    covered: &dyn Fn(V, V) -> bool,
    scratch: &mut Model,
    dec: &mut Decider,
) -> Result<Vec<ViewStroke>, Refusal> {
    let (size, off) = (skin.size, skin.off);
    let step = size / STEPS;
    let mut strokes = Vec::new();
    for run in &skin.runs {
        // The run in pieces no longer than a step, each with whether it is hidden.
        let mut pieces: Vec<(V, V, bool)> = Vec::new();
        for pair in run.points.windows(2) {
            let [(a, m), (b, n)] = [pair[0], pair[1]];
            let length = far(a, b);
            if length <= 0.0 {
                continue;
            }
            let count = (length / step).ceil().clamp(1.0, STEPS) as usize;
            dec.charge_work(count as u64)?;
            for k in 0..count {
                let at = |t: f64| add(a, times(sub(b, a), t));
                let t = (k as f64 + 0.5) / count as f64;
                let way = unit(add(m, times(sub(n, m), t)));
                let test = add(at(t), times(way, off));
                pieces.push((
                    at(k as f64 / count as f64),
                    at((k + 1) as f64 / count as f64),
                    covered(at(t), test),
                ));
            }
        }
        // A single piece between two of the other kind is the sampling's own noise.
        for k in 1..pieces.len().saturating_sub(1) {
            if pieces[k - 1].2 == pieces[k + 1].2 && far(pieces[k].0, pieces[k].1) < 0.5 * step {
                pieces[k].2 = pieces[k - 1].2;
            }
        }
        let mut start = 0;
        while start < pieces.len() {
            let hidden = pieces[start].2;
            let mut end = start;
            let mut line = vec![pieces[start].0];
            while end < pieces.len() && pieces[end].2 == hidden {
                line.push(pieces[end].1);
                end += 1;
            }
            start = end;
            let visibility = if hidden {
                Visibility::Hidden
            } else {
                Visibility::Visible
            };
            strokes.push(stroke(model, scratch, run, &line, visibility, size, dec)?);
        }
    }
    strokes.sort_by_key(|s| s.source);
    Ok(strokes)
}

/// One piece of a run as a stroke: on the edge's own line or circle, on a line where it is
/// straight, and else on the spline of degree one through its points.
fn stroke(
    model: &Model,
    scratch: &mut Model,
    run: &Run,
    line: &[V],
    visibility: Visibility,
    size: f64,
    dec: &mut Decider,
) -> Result<ViewStroke, Refusal> {
    let (first, last) = (line[0], line[line.len() - 1]);
    let own = match run.source {
        StrokeSource::Edge(edge) => Some(own_curve(model, edge)),
        StrokeSource::Contour(_) => None,
    };
    let point = |scratch: &mut Model, p: V| -> Result<_, Refusal> {
        Ok(scratch.geom_mut().add_point(PointDef::Explicit(exact(p)?)))
    };
    let (curve, start, end) = if let Some((Curve::Circle(circle), sense)) = own {
        let carrier = scratch.geom_mut().add_curve(Curve::Circle(circle));
        if far(first, last) <= 1e-9 * size {
            (carrier, None, None)
        } else {
            let (from, to) = match sense {
                Sense::Same => (first, last),
                Sense::Reversed => (last, first),
            };
            (
                carrier,
                Some(point(scratch, from)?),
                Some(point(scratch, to)?),
            )
        }
    } else {
        let along = unit(sub(last, first));
        let straight = far(first, last) > 0.0
            && line.iter().all(|&p| {
                let off = sub(p, first);
                let beside = sub(off, times(along, dot(off, along)));
                dot(beside, beside).sqrt() <= 1e-7 * size
            });
        if straight {
            let [a, b] = [exact(first)?, exact(last)?];
            let carrier = scratch.geom_mut().add_curve(Curve::Line(Line {
                origin: a.clone(),
                dir: Vector3::new(&b.x - &a.x, &b.y - &a.y, &b.z - &a.z),
            }));
            (
                carrier,
                Some(point(scratch, first)?),
                Some(point(scratch, last)?),
            )
        } else {
            let count = line.len();
            let whole = |k: usize| Rational::from(k as i64);
            let knots = std::iter::once(whole(0))
                .chain((0..count).map(whole))
                .chain(std::iter::once(whole(count - 1)))
                .collect();
            let controls = line
                .iter()
                .map(|&p| exact(p))
                .collect::<Result<Vec<_>, _>>()?;
            let weights = vec![Real::from_i64(1); count];
            let spline = BSplineCurve::new(1, knots, controls, weights, dec)?;
            let carrier = scratch.geom_mut().add_curve(Curve::BSpline(spline));
            if far(first, last) <= 1e-9 * size {
                // A loop is its whole carrier.
                (carrier, None, None)
            } else {
                (
                    carrier,
                    Some(point(scratch, first)?),
                    Some(point(scratch, last)?),
                )
            }
        }
    };
    Ok(ViewStroke {
        source: run.source,
        curve,
        start,
        end,
        visibility,
        smooth: run.smooth,
        seam: run.seam,
        fit: None,
    })
}

fn own_curve(model: &Model, edge: EdgeId) -> (Curve, Sense) {
    let edge = model.edge(edge);
    (model.geom().curve(edge.curve).clone(), edge.sense)
}
