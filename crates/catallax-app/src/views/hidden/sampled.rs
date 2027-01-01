//! The view of a body that is not exact, whose outlines no exact construction gives: one
//! with stored tolerances, or with faces known by their parameters alone. It is taken from the
//! body's display mesh in binary64, as OpenCASCADE's `HLRBRep_PolyAlgo` draws from a
//! triangulation. Contours run where the surface normal turns across the view, edges are
//! the mesh's own, and a piece is hidden where a triangle lies between it and the viewer.
//! The answer carries [`VIEW_SAMPLED_MARK`] with the chord it was sampled to. Nothing is
//! proved.

use std::collections::{BTreeMap, HashMap};

use catallax_import::tolerant::edit::face_normals;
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
/// The lean of a normal towards the viewer under which the surface is edge-on there. A
/// wider band would swallow the silhouette of a face that is seen nearly end on.
const EDGE_ON: f64 = 1e-4;
/// The lean under which a smooth edge is the outline seen from that side: it is judged by
/// the surfaces' own normals, over the whole edge.
const OUTLINE: f64 = 0.02;
/// The cosine of the angle that the two normals of a smooth edge stay within.
const SMOOTH: f64 = 0.999_986;
/// A contour shorter than this share of the body's size is noise of the mesh.
const NOISE: f64 = 5e-3;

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
    /// A contour of a hollow side, which the body hides wherever it runs.
    hollow: bool,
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
    let onto = |p: V| [dot(p, sheet.u), dot(p, sheet.v)];
    let strokes = strokes(model, &skin, &onto, &covered, &mut scratch, dec)?;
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
        let onto = |p: V| {
            let p = placed(placement, p);
            [dot(p, sheet.u), dot(p, sheet.v)]
        };
        let own = strokes(definition.model, skin, &onto, &alone, &mut scratch, dec)?;
        for stroke in strokes(definition.model, skin, &onto, &among, &mut scratch, dec)? {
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

    let surfaces = face_normals(model, body, dec).ok();
    let mut runs = Vec::new();
    for range in &mesh.faces {
        for line in contours(
            &mesh.triangles[range.triangles.clone()],
            &weld,
            positions,
            &normals,
            d,
        ) {
            // A step toward the viewer from a contour: where the way out of the body turns
            // away from the viewer over it, the surface comes round into the sight line.
            let turns = |p: V| {
                let surfaces = surfaces.as_ref()?;
                let here = surfaces.outward(range.face, p)?;
                let on = surfaces.outward(range.face, add(p, times(d, 1e-3 * size)))?;
                // By more than a bend of twice the body's size would turn it.
                Some(dot(on, d) - dot(here, d) < -5e-4)
            };
            let places = line.len().min(5);
            dec.charge_work(32 * places as u64)?;
            let away = (0..places)
                .filter(|k| {
                    let i = (2 * k + 1) * line.len() / (2 * places);
                    turns(line[i].0) == Some(true)
                })
                .count();
            runs.push(Run {
                source: StrokeSource::Contour(range.face),
                points: line,
                smooth: false,
                seam: false,
                hollow: 2 * away > places,
            });
        }
    }
    let lines = runs.len();
    // Edges. One between two faces is smooth or sharp along its whole length, as their
    // surfaces have it; one the surfaces say nothing of is cut where the mesh turns.
    // The triangles beside one piece of an edge, each with its face and the surface's own
    // normal just inside that face from the middle of the piece.
    let beside = |a: usize, b: usize, ask: bool| {
        let [from, to] = [weld[a], weld[b]];
        let near = sides
            .get(&(from.min(to), from.max(to)))
            .map_or(&[][..], Vec::as_slice);
        let middle = times(add(positions[a], positions[b]), 0.5);
        near.iter()
            .map(|&k| {
                let t = &mesh.triangles[k];
                let [p, q, r] = t.vertices.map(|i| positions[i]);
                let way = unit(cross(sub(q, p), sub(r, p)));
                let third = t
                    .vertices
                    .iter()
                    .find(|&&v| weld[v] != from && weld[v] != to);
                let own = third.filter(|_| ask).and_then(|&v| {
                    let inside = add(middle, times(sub(positions[v], middle), 0.01));
                    surfaces.as_ref()?.outward(t.face, inside)
                });
                (t.face, way, own)
            })
            .collect::<Vec<_>>()
    };
    for edge in &mesh.edges {
        // Whether the faces' surfaces keep one tangent plane along the edge, and whether
        // it is edge-on all along, from up to nine places of it.
        let pieces = edge.vertices.len().saturating_sub(1);
        let places = pieces.min(9);
        dec.charge_work(16 * places as u64)?;
        let looked: Vec<[V; 2]> = (0..places)
            .filter_map(|k| {
                let i = (2 * k + 1) * pieces / (2 * places);
                let near = beside(edge.vertices[i], edge.vertices[i + 1], true);
                match near[..] {
                    [(_, _, Some(m)), (_, _, Some(n))] => Some([m, n]),
                    _ => None,
                }
            })
            .collect();
        let known = (!looked.is_empty()).then(|| looked.iter().all(|[m, n]| dot(*m, *n) > SMOOTH));
        // A smooth edge, or a seam, where the surface is edge-on all along is the outline
        // seen from there, and drawn as one.
        let on = |[m, n]: &[V; 2]| dot(unit(add(*m, *n)), d).abs() < OUTLINE;
        let outline = known == Some(true) && looked.iter().all(on);
        let mut run: Option<Run> = None;
        for pair in edge.vertices.windows(2) {
            let [a, b] = [pair[0], pair[1]];
            let near = beside(a, b, false);
            let ways: Vec<V> = near.iter().map(|(_, way, _)| *way).collect();
            let out = unit(ways.iter().fold([0.0; 3], |sum, way| add(sum, *way)));
            let mut faces: Vec<FaceId> = near.iter().map(|(face, _, _)| *face).collect();
            faces.sort_unstable();
            faces.dedup();
            let seam = faces.len() == 1 && ways.len() == 2 && !outline;
            let smooth = !seam
                && !outline
                && known.unwrap_or_else(|| {
                    ways.len() == 2
                        && dot(ways[0], ways[1]) > 0.98
                        && (dot(ways[0], d) > 0.0) == (dot(ways[1], d) > 0.0)
                });
            match &mut run {
                Some(run) if run.smooth == smooth && run.seam == seam => {
                    run.points.push((positions[b], out));
                }
                _ => {
                    runs.extend(run.take());
                    run = Some(Run {
                        source: StrokeSource::Edge(edge.edge),
                        points: vec![(positions[a], out), (positions[b], out)],
                        smooth,
                        seam,
                        hollow: false,
                    });
                }
            }
        }
        runs.extend(run);
    }
    // A contour that runs along a drawn edge is that edge a second time.
    let drawn = Beside::new(
        runs[lines..].iter().filter(|run| !run.smooth),
        chord.max(size * 2e-3),
    );
    let mut k = 0;
    runs.retain(|run| {
        k += 1;
        // Asked all along: a straight contour has points only at its ends, which may
        // both lie on edges.
        k > lines
            || !run.points.windows(2).all(|pair| {
                let [a, b] = [pair[0].0, pair[1].0];
                let count = (far(a, b) / drawn.near).ceil().clamp(1.0, 64.0) as usize;
                (0..=count).all(|i| drawn.holds(add(a, times(sub(b, a), i as f64 / count as f64))))
            })
    });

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

/// The contours of one face: across each triangle whose corners face both ways, from one
/// side to the other where the normal turns, and joined into lines. A corner where the
/// surface is edge-on is on the contour, so a face seen edge-on has none.
fn contours(
    triangles: &[catallax_mesh::Triangle],
    weld: &[usize],
    positions: &[V],
    normals: &HashMap<(FaceId, usize), V>,
    d: V,
) -> Vec<Vec<(V, V)>> {
    type Key = (usize, usize);
    let mut crossings: BTreeMap<Key, (V, V)> = BTreeMap::new();
    let mut segments: Vec<[Key; 2]> = Vec::new();
    // Edges with both ends on the contour, and which sides the faces beside them lean to.
    let mut along: BTreeMap<Key, [bool; 2]> = BTreeMap::new();
    for t in triangles {
        let normal = t.vertices.map(|i| unit(normals[&(t.face, weld[i])]));
        let lean = normal.map(|n| dot(n, d));
        let side = lean.map(|s| i8::from(s > EDGE_ON) - i8::from(s < -EDGE_ON));
        let on: Vec<usize> = (0..3).filter(|&i| side[i] == 0).collect();
        if let [i, j] = on[..] {
            let [from, to] = [weld[t.vertices[i]], weld[t.vertices[j]]];
            for (own, i) in [(from, i), (to, j)] {
                crossings.insert((own, own), (positions[t.vertices[i]], normal[i]));
            }
            let seen = along.entry((from.min(to), from.max(to))).or_default();
            seen[usize::from(side[3 - i - j] > 0)] = true;
            continue;
        }
        let mut ends = Vec::new();
        for i in 0..3 {
            let j = (i + 1) % 3;
            if side[i] == 0 {
                let own = weld[t.vertices[i]];
                crossings.insert((own, own), (positions[t.vertices[i]], normal[i]));
                ends.push((own, own));
            }
            if side[i] * side[j] >= 0 {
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
        let turns = side.contains(&1) && side.contains(&-1);
        if let [a, b] = ends[..]
            && turns
        {
            segments.push([a, b]);
        }
    }
    segments.extend(
        along
            .into_iter()
            .filter(|(_, seen)| seen[0] && seen[1])
            .map(|((a, b), _)| [(a, a), (b, b)]),
    );
    let mut at: BTreeMap<Key, Vec<usize>> = BTreeMap::new();
    for (k, ends) in segments.iter().enumerate() {
        for end in ends {
            at.entry(*end).or_default().push(k);
        }
    }
    let mut used = vec![false; segments.len()];
    // Lines with an end first, so that each is walked from it.
    let mut order: Vec<usize> = (0..segments.len()).collect();
    order.sort_by_key(|&k| segments[k].iter().all(|end| at[end].len() > 1));
    let mut lines = Vec::new();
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
        lines.push(line.iter().map(|key| crossings[key]).collect());
    }
    lines
}

/// The segments of some runs, to ask whether a point lies on them.
struct Beside {
    near: f64,
    cells: HashMap<[i64; 3], Vec<[V; 2]>>,
}

impl Beside {
    fn new<'a>(runs: impl Iterator<Item = &'a Run>, near: f64) -> Self {
        let mut cells: HashMap<[i64; 3], Vec<[V; 2]>> = HashMap::new();
        let width = 4.0 * near;
        for run in runs {
            for pair in run.points.windows(2) {
                let [a, b] = [pair[0].0, pair[1].0];
                let count = (far(a, b) / width).ceil().clamp(1.0, 1024.0) as usize;
                for k in 0..count {
                    let at = |k: usize| add(a, times(sub(b, a), k as f64 / count as f64));
                    let [p, q] = [at(k), at(k + 1)];
                    let low: [i64; 3] =
                        std::array::from_fn(|i| ((p[i].min(q[i]) - near) / width).floor() as i64);
                    let high: [i64; 3] =
                        std::array::from_fn(|i| ((p[i].max(q[i]) + near) / width).floor() as i64);
                    for x in low[0]..=high[0] {
                        for y in low[1]..=high[1] {
                            for z in low[2]..=high[2] {
                                cells.entry([x, y, z]).or_default().push([p, q]);
                            }
                        }
                    }
                }
            }
        }
        Self { near, cells }
    }

    fn holds(&self, p: V) -> bool {
        let key = p.map(|x| (x / (4.0 * self.near)).floor() as i64);
        self.cells.get(&key).is_some_and(|near| {
            near.iter().any(|&[a, b]| {
                let along = sub(b, a);
                let t = (dot(sub(p, a), along) / dot(along, along).max(f64::MIN_POSITIVE))
                    .clamp(0.0, 1.0);
                far(p, add(a, times(along, t))) <= self.near
            })
        })
    }
}

/// For each segment of each run, the places along it where another line crosses it on the
/// sheet.
fn crossings(runs: &[Run], onto: &dyn Fn(V) -> [f64; 2], size: f64) -> Vec<Vec<Vec<f64>>> {
    let flat: Vec<Vec<[f64; 2]>> = runs
        .iter()
        .map(|run| run.points.iter().map(|(p, _)| onto(*p)).collect())
        .collect();
    let width = size / 64.0;
    let mut cells: HashMap<(i64, i64), Vec<(usize, usize)>> = HashMap::new();
    let mut cuts: Vec<Vec<Vec<f64>>> = flat
        .iter()
        .map(|run| vec![Vec::new(); run.len().saturating_sub(1)])
        .collect();
    let mut met = std::collections::HashSet::new();
    for (r, run) in flat.iter().enumerate() {
        for (k, pair) in run.windows(2).enumerate() {
            let [a, b] = [pair[0], pair[1]];
            let span = |axis: usize| {
                let [low, high] = [a[axis].min(b[axis]), a[axis].max(b[axis])];
                [low, high].map(|x| (x / width).floor() as i64)
            };
            let [across, up] = [span(0), span(1)];
            for i in across[0]..=across[1] {
                for j in up[0]..=up[1] {
                    let here = cells.entry((i, j)).or_default();
                    for &(other, m) in here.iter() {
                        // A run's own neighbours meet at their ends and do not cross.
                        if other == r && k.abs_diff(m) <= 1 || !met.insert((r, k, other, m)) {
                            continue;
                        }
                        let [c, e] = [flat[other][m], flat[other][m + 1]];
                        let one = [b[0] - a[0], b[1] - a[1]];
                        let two = [e[0] - c[0], e[1] - c[1]];
                        let turn = one[0] * two[1] - one[1] * two[0];
                        if turn == 0.0 {
                            continue;
                        }
                        let from = [c[0] - a[0], c[1] - a[1]];
                        let s = (from[0] * two[1] - from[1] * two[0]) / turn;
                        let t = (from[0] * one[1] - from[1] * one[0]) / turn;
                        let within = |x: f64| (-1e-9..=1.0 + 1e-9).contains(&x);
                        if within(s) && within(t) {
                            cuts[r][k].push(s.clamp(0.0, 1.0));
                            cuts[other][m].push(t.clamp(0.0, 1.0));
                        }
                    }
                    here.push((r, k));
                }
            }
        }
    }
    cuts
}

/// Takes the sampling's own flicker away. Between two crossings a line has one class,
/// unless a part of it that is long enough to be seen has the other: something whose line
/// is not drawn, or another part of an assembly, may begin to hide it there.
fn settle(pieces: &mut [(V, V, bool, bool)], step: f64) {
    let mut start = 0;
    while start < pieces.len() {
        let mut end = start + 1;
        while end < pieces.len() && !pieces[end].3 {
            end += 1;
        }
        let stretch = &mut pieces[start..end];
        let long = |own: &[(V, V, bool, bool)]| own.iter().map(|p| far(p.0, p.1)).sum::<f64>();
        // The runs of one class, by where they end.
        let mut ends: Vec<usize> = (1..stretch.len())
            .filter(|&k| stretch[k].2 != stretch[k - 1].2)
            .collect();
        ends.push(stretch.len());
        let mut from = 0;
        let runs: Vec<(usize, usize, f64)> = ends
            .into_iter()
            .map(|to| {
                let run = (from, to, long(&stretch[from..to]));
                from = to;
                run
            })
            .collect();
        if runs.iter().all(|run| run.2 < 3.0 * step) {
            let hidden: f64 = runs
                .iter()
                .filter(|run| stretch[run.0].2)
                .map(|run| run.2)
                .sum();
            let most = 2.0 * hidden > long(stretch);
            for piece in stretch.iter_mut() {
                piece.2 = most;
            }
        } else {
            // Each short run takes the class of the long one before it, or of the
            // first long one.
            let mut class = runs
                .iter()
                .find(|run| run.2 >= 3.0 * step)
                .map(|run| stretch[run.0].2)
                .unwrap_or_default();
            for (from, to, length) in runs {
                if length >= 3.0 * step {
                    class = stretch[from].2;
                } else {
                    for piece in &mut stretch[from..to] {
                        piece.2 = class;
                    }
                }
            }
        }
        start = end;
    }
}

/// The runs of a skin cut into visible and hidden strokes. `covered` is asked for a point
/// of a run, both on the surface and just off it.
fn strokes(
    model: &Model,
    skin: &Skin,
    onto: &dyn Fn(V) -> [f64; 2],
    covered: &dyn Fn(V, V) -> bool,
    scratch: &mut Model,
    dec: &mut Decider,
) -> Result<Vec<ViewStroke>, Refusal> {
    let (size, off) = (skin.size, skin.off);
    let step = size / STEPS;
    let mut strokes = Vec::new();
    let cuts = crossings(&skin.runs, onto, size);
    for (run, cuts) in skin.runs.iter().zip(cuts) {
        let long: f64 = run.points.windows(2).map(|p| far(p[0].0, p[1].0)).sum();
        if matches!(run.source, StrokeSource::Contour(_)) && long < NOISE * size {
            continue;
        }
        // The run in pieces no longer than a step, each with whether it is hidden and
        // whether another line crosses the run where it starts.
        let mut pieces: Vec<(V, V, bool, bool)> = Vec::new();
        let mut crossed = false;
        for (pair, mut cuts) in run.points.windows(2).zip(cuts) {
            let [(a, m), (b, n)] = [pair[0], pair[1]];
            let length = far(a, b);
            if length <= 0.0 {
                continue;
            }
            cuts.extend([0.0, 1.0]);
            cuts.sort_by(f64::total_cmp);
            for (i, part) in cuts.windows(2).enumerate() {
                // A crossing at the very end of a segment starts the next one's first piece.
                crossed |= i > 0;
                let [low, high] = [part[0], part[1]];
                if high - low <= 1e-9 {
                    continue;
                }
                let count = (length * (high - low) / step).ceil().clamp(1.0, STEPS) as usize;
                dec.charge_work(count as u64)?;
                for k in 0..count {
                    let at = |t: f64| add(a, times(sub(b, a), t));
                    let share = |k: f64| low + (high - low) * k / count as f64;
                    let t = share(k as f64 + 0.5);
                    let way = unit(add(m, times(sub(n, m), t)));
                    let test = add(at(t), times(way, off));
                    pieces.push((
                        at(share(k as f64)),
                        at(share(k as f64 + 1.0)),
                        run.hollow || covered(at(t), test),
                        std::mem::take(&mut crossed),
                    ));
                }
            }
        }
        settle(&mut pieces, step);
        // A contour is straight where it is within the mesh's own error of a line.
        let straight = match run.source {
            StrokeSource::Contour(_) => 0.5 * off,
            StrokeSource::Edge(_) => 1e-7 * size,
        };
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
            // A line seen end on is a dot, and no line of the drawing.
            let first = onto(line[0]);
            let dot_sized = |p: &V| {
                let at = onto(*p);
                (at[0] - first[0]).hypot(at[1] - first[1]) <= 1e-6 * size
            };
            if line.iter().all(dot_sized) {
                continue;
            }
            let visibility = if hidden {
                Visibility::Hidden
            } else {
                Visibility::Visible
            };
            strokes.push(stroke(
                model,
                scratch,
                run,
                &line,
                visibility,
                [size, straight],
                dec,
            )?);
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
    // The body's size, and how far from a line the points of a straight piece may be.
    [size, bend]: [f64; 2],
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
        // A cut lies on a chord of the circle; an end of a stroke lies on the circle.
        let value = |x: &Real| x.to_f64();
        let centre = [&circle.center.x, &circle.center.y, &circle.center.z].map(value);
        let axis = unit([&circle.normal.x, &circle.normal.y, &circle.normal.z].map(value));
        let radius = circle.radius_sq.to_f64().sqrt();
        let onto = |p: V| {
            let from = sub(p, centre);
            let out = unit(sub(from, times(axis, dot(from, axis))));
            add(centre, times(out, radius))
        };
        let [first, last] = [onto(first), onto(last)];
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
                dot(beside, beside).sqrt() <= bend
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
