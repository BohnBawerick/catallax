//! Hidden-line view of several placed solids that hide each other.
//!
//! Each part is seen alone first, by the single-solid view, in its own
//! coordinates along the direction its placement gives. Instances of one part
//! seen from one side share that view, so its generators, cuts and rays are
//! found once. A piece the part hides itself stays hidden. Every other piece
//! is cut where another part's outline passes in front of it and classified
//! by rays against that part, by the same cuts, sample points and rays as
//! the single view. The parts are taken one at a time, nearest first, so what
//! one hides the next need not cut.
//!
//! The rays run in the other part's coordinates: a placement is an exact
//! isometry, so the point is carried across instead of the solid, and one
//! part's scene serves every instance. The cuts of one part on another depend
//! only on how the two stand to each other, so pairs that stand alike share
//! them.
//!
//! A part can hide a stroke only where their sheet boxes meet and the part
//! reaches nearer the viewer. That test runs first, on binary64 boxes that
//! hold the solids, for each pair of instances and then for each stroke:
//! OpenCASCADE's `HLRBRep_Data::Update` and `HLRBRep_Hider` discard faces by
//! the same minimum and maximum bounds before any intersection.

use std::collections::{BTreeMap, btree_map::Entry};
use std::rc::Rc;

use catallax_intersect::{CurveSurface, intersect_curve_surface};
use catallax_numbers::{
    Answer, Answered, Decider, MarkLog, Rational, Refusal, operation_budget_active,
    with_operation_budget,
};
use catallax_shapes::{
    CurveId, Isometry, Point3, PointDef, PointId, RVector3, Surface, SurfaceId, Vector3,
};
use catallax_topology::numerical::tolerance;
use catallax_topology::{FaceId, Model};

use super::super::drawing::{DrawnCurve, drawing_curve, natural_ends};
use super::super::float::{dot, rational, unit_direction};
use super::super::parts::{DrawingPlacement, PartDefinition, PartInstance, checked, edge_faces};
use super::super::stops_the_view;
use super::geo::{self, Box3, Geo, Sheet, V3};
use super::{
    Cover, Cut, Form, HiddenLineView, Label, Notes, Part, Piece, Run, Start, Stroke, StrokeSource,
    ViewStroke, Visibility, carry_labels, charged, cut_pair, hull_box, merge, pieces, point64,
    prepare, ray, ray_start, resolve, sample, settle, shade, slack, split_covered, undecided,
};
use crate::queries::{QueryRefusal, sign, unless_spent};

/// One stroke of an assembly view, with the instance, faces and edge it
/// comes from.
#[derive(Clone, Debug)]
pub struct AssemblyStroke {
    /// Index of the instance.
    pub instance: usize,
    /// The part faces it lies on: an edge's faces, or a contour's face.
    pub faces: Vec<FaceId>,
    /// The stroke, whose [`ViewStroke::source`] names the part's edge or face.
    /// Its handles belong to the instance's view and are in part coordinates.
    pub stroke: ViewStroke,
}

/// How one instance takes part in a view.
#[derive(Clone, Debug)]
pub struct InstanceView {
    /// Index into [`AssemblyView::views`].
    pub view: usize,
    /// Why the part's own view was not found, as when it is not a solid or
    /// its work ran out. Such an instance's strokes are its edges alone, all
    /// [`Visibility::Uncertain`], and every stroke it may cover is uncertain.
    pub refused: Option<Refusal>,
    /// Where the part stands, in binary64.
    pub placement: DrawingPlacement,
}

/// A hidden-line view of several placed parts for one direction.
#[derive(Clone, Debug)]
pub struct AssemblyView {
    /// Each part seen alone, once for each side its instances show. The models
    /// also hold the cuts other parts make. A part whose own view was not
    /// found has its definition's model and its edges here.
    pub views: Vec<HiddenLineView>,
    /// The instances, in input order.
    pub instances: Vec<InstanceView>,
    /// Every stroke, by instance and then in the order of its part's view.
    pub strokes: Vec<AssemblyStroke>,
}

/// One part seen along one direction of its own.
struct Seen {
    part: Part,
    /// What it shows alone, in stroke order.
    runs: Vec<Run>,
    /// A box of the whole solid, or `None` without one.
    bounds: Option<Box3>,
}

impl Seen {
    fn runs_of(&self, stroke: usize) -> &[Run] {
        let from = self.runs.partition_point(|r| r.stroke < stroke);
        let to = self.runs.partition_point(|r| r.stroke <= stroke);
        &self.runs[from..to]
    }
}

/// The assembly's sheet axes and view direction in part coordinates, with
/// what the translation adds along each.
struct Frame {
    axes: [V3; 3],
    shift: V3,
}

/// Where something lies on the assembly's sheet, and its nearest and farthest
/// depths toward the viewer.
#[derive(Clone, Copy)]
struct Extent {
    sheet: [f64; 4],
    near: f64,
    far: f64,
}

impl Extent {
    const NOTHING: Extent = Extent {
        sheet: [
            f64::INFINITY,
            f64::INFINITY,
            f64::NEG_INFINITY,
            f64::NEG_INFINITY,
        ],
        near: f64::NEG_INFINITY,
        far: f64::INFINITY,
    };

    const EVERYWHERE: Extent = Extent {
        sheet: [
            f64::NEG_INFINITY,
            f64::NEG_INFINITY,
            f64::INFINITY,
            f64::INFINITY,
        ],
        near: f64::INFINITY,
        far: f64::NEG_INFINITY,
    };

    fn stroke(frame: &Frame, s: &Stroke) -> Extent {
        Extent::span(frame, s, s.range)
    }

    fn run(frame: &Frame, s: &Stroke, run: &Run) -> Extent {
        // The last run of a closed spline passes its domain's end.
        let past = run.piece.3 > s.geo.whole()[1] && matches!(s.geo, Geo::Spline { .. });
        let span = if past {
            s.range
        } else {
            [run.piece.2, run.piece.3]
        };
        Extent::span(frame, s, span)
    }

    fn span(frame: &Frame, s: &Stroke, [from, to]: [f64; 2]) -> Extent {
        let wide = s.fit.as_ref().map_or(0.0, |f| f.tolerance_mm);
        let [x, y, z] = std::array::from_fn(|k| {
            let (lo, hi) = s.geo.range(from, to, frame.axes[k]);
            [lo + frame.shift[k] - wide, hi + frame.shift[k] + wide]
        });
        Extent {
            sheet: [x[0], y[0], x[1], y[1]],
            near: z[1],
            far: z[0],
        }
    }

    fn point(frame: &Frame, p: V3) -> Extent {
        let [x, y, z] = std::array::from_fn(|k| dot(p, frame.axes[k]) + frame.shift[k]);
        Extent {
            sheet: [x, y, x, y],
            near: z,
            far: z,
        }
    }

    fn and(self, o: Extent) -> Extent {
        Extent {
            sheet: [
                self.sheet[0].min(o.sheet[0]),
                self.sheet[1].min(o.sheet[1]),
                self.sheet[2].max(o.sheet[2]),
                self.sheet[3].max(o.sheet[3]),
            ],
            near: self.near.max(o.near),
            far: self.far.min(o.far),
        }
    }

    /// The solid of a view. Its edges and generators bound it on the sheet. A
    /// ruled face reaches no nearer than its edges; any other face, by its box.
    fn solid(frame: &Frame, part: &Part) -> Extent {
        let mut all = Extent::NOTHING;
        for s in &part.strokes {
            all = all.and(Extent::stroke(frame, s));
        }
        for &(_, p) in &part.scene.vertices {
            all = all.and(Extent::point(frame, p));
        }
        for &(face, bounds) in &part.scene.faces {
            let missing = part.scene.unsupported.contains(&face);
            if !missing
                && matches!(
                    part.scratch.geom().surface(part.scratch.face(face).surface),
                    Surface::Plane(_)
                        | Surface::Cylinder(_)
                        | Surface::EllipticCylinder(_)
                        | Surface::Cone(_)
                )
            {
                continue;
            }
            let reach = Extent::boxed(frame, bounds);
            all.near = all.near.max(reach.near);
            all.far = all.far.min(reach.far);
            if missing {
                all = all.and(reach);
            }
        }
        all
    }

    fn boxed(frame: &Frame, bounds: Option<Box3>) -> Extent {
        bounds.map_or(Extent::EVERYWHERE, |b| {
            geo::corners(&b)
                .into_iter()
                .fold(Extent::NOTHING, |e, p| e.and(Extent::point(frame, p)))
        })
    }

    /// Whether something here may hide something at `o`.
    fn may_hide(&self, o: &Extent, margin: f64) -> bool {
        let (a, b) = (self.sheet, o.sheet);
        a[0] <= b[2] + margin
            && b[0] <= a[2] + margin
            && a[1] <= b[3] + margin
            && b[1] <= a[3] + margin
            && self.near >= o.far - margin
    }
}

/// A part whose own view was not found: its edges as they stand in its model,
/// undecided, and the faces beside each. Listing them takes no work.
struct Bare {
    view: HiddenLineView,
    faces: Vec<Vec<FaceId>>,
}

impl Bare {
    fn new(definition: PartDefinition) -> Self {
        let PartDefinition { model, body } = definition;
        let mut strokes = Vec::new();
        let mut faces = Vec::new();
        for edge in model.edges_of_body(body) {
            let stored = model.edge(edge);
            let (start, end) = natural_ends(model, stored);
            let (beside, seam) = edge_faces(model, edge);
            strokes.push(ViewStroke {
                source: StrokeSource::Edge(edge),
                curve: stored.curve,
                start,
                end,
                visibility: Visibility::Uncertain,
                smooth: false,
                seam,
                fit: None,
            });
            faces.push(beside);
        }
        let view = HiddenLineView {
            model: model.clone(),
            strokes,
            unsupported: Vec::new(),
        };
        Bare { view, faces }
    }
}

struct Placed {
    view: Option<usize>,
    /// For an instance without a view, its index into [`Scene::bare`].
    bare: usize,
    /// For an instance without a view, a box of its part.
    bounds: Option<Box3>,
    to_world: Isometry,
    to_part: Isometry,
    frame: Frame,
    extent: Extent,
}

/// An outline stroke of another part in a part's coordinates, in binary64.
struct Image {
    geo: Geo,
    sheet: [f64; 4],
    near: f64,
}

type Cuts = Rc<Vec<(PointId, Option<f64>)>>;

/// Two views that stand to each other in one way.
struct Pair {
    /// From the second part's coordinates to the first's.
    map: Isometry,
    /// The second's strokes in the first's coordinates; `None` for one that
    /// hides nothing.
    images: Vec<Option<Image>>,
    /// The same strokes in the first's model, placed when first needed.
    placed: Vec<Option<Stroke>>,
    /// The second's faces in the first's coordinates, by surface, with a box
    /// of each and of them all; `None` without one.
    faces: Vec<(SurfaceId, Option<Box3>)>,
    bounds: Option<Box3>,
    /// The same surfaces in the first's model, placed when first needed.
    surfaces: BTreeMap<SurfaceId, SurfaceId>,
    /// The cuts they make on each of the first's strokes.
    cuts: BTreeMap<usize, Cuts>,
}

/// What decides a ray toward the viewer into one part: its line, by the foot
/// of the origin's plane across the view, and its start, left out where the
/// whole part lies ahead of it.
type Sight = (Vec<Rational>, Option<Rational>);

/// The sight of a ray from a rational point; `None` from any other. Lined-up
/// parts, as in a pattern, look along the same lines again and again.
fn sight(part: &Part, bounds: Option<Box3>, p: &Point3, p64: V3, margin: f64) -> Option<Sight> {
    let (at, d) = (p.rational_components()?, part.d.rational_components()?);
    let along = |v: [&Rational; 3]| (0..3).fold(Rational::zero(), |sum, k| sum + v[k] * d[k]);
    let depth = along(at) / along(d);
    let foot = (0..3).map(|k| at[k] - &(&depth * d[k])).collect();
    let far = bounds.map_or(f64::NEG_INFINITY, |b| {
        let depths = geo::corners(&b).map(|q| dot(q, part.d64));
        depths.into_iter().fold(f64::INFINITY, f64::min)
    });
    let ahead = dot(p64, part.d64) < far - margin;
    Some((foot, (!ahead).then_some(depth)))
}

/// Which two views a pair holds and how they stand: the rational entries of
/// their relative motion, or for an irrational one the two instances.
type PairKey = (usize, usize, Vec<Rational>, [usize; 2]);

fn motion64(map: &Isometry, dec: &mut Decider) -> Result<([V3; 3], V3), Refusal> {
    let placed = DrawingPlacement::new(map, dec)?;
    Ok((placed.matrix, placed.translation))
}

fn motion_key(map: &Isometry) -> Option<Vec<Rational>> {
    let matrix = map.rational_matrix()?;
    let translation = map.translation.rational_components()?;
    Some(
        matrix
            .into_iter()
            .flatten()
            .chain(translation)
            .cloned()
            .collect(),
    )
}

impl Pair {
    fn new(map: Isometry, first: &Part, second: &Part, dec: &mut Decider) -> Result<Self, Refusal> {
        let (m, t) = motion64(&map, dec)?;
        let images: Vec<Option<Image>> = second
            .strokes
            .iter()
            .map(|s| {
                s.occluder.then(|| {
                    let geo = s.geo.placed(&m, t);
                    Image {
                        sheet: first.sheet.bounds(&geo, s.range[0], s.range[1]),
                        near: geo.range(s.range[0], s.range[1], first.d64).1,
                        geo,
                    }
                })
            })
            .collect();
        let moved = |b: Option<Box3>| {
            let corners = geo::corners(&b?).map(|p| std::array::from_fn(|k| dot(m[k], p) + t[k]));
            corners.map(geo::point_box).into_iter().reduce(geo::union)
        };
        let faces: Vec<(SurfaceId, Option<Box3>)> = second
            .scene
            .faces
            .iter()
            .map(|&(face, b)| (second.scratch.face(face).surface, moved(b)))
            .collect();
        let boxes = faces.iter().map(|f| f.1);
        Ok(Self {
            map,
            bounds: boxes.reduce(|a, b| Some(geo::union(a?, b?))).flatten(),
            faces,
            surfaces: BTreeMap::new(),
            placed: images.iter().map(|_| None).collect(),
            images,
            cuts: BTreeMap::new(),
        })
    }

    /// The cuts of the second view's outlines on stroke `i` of the first.
    #[allow(clippy::too_many_arguments)]
    fn cuts(
        &mut self,
        seen: &mut [Seen],
        [a, b]: [usize; 2],
        i: usize,
        margin: f64,
        marks: &mut MarkLog,
        dec: &mut Decider,
    ) -> Result<Cuts, Refusal> {
        if let Some(cuts) = self.cuts.get(&i) {
            return Ok(cuts.clone());
        }
        let tolerance = |s: &Stroke| s.fit.as_ref().map_or(0.0, |f| f.tolerance_mm);
        let (x, far, own) = {
            let part = &seen[a].part;
            let s = &part.strokes[i];
            let far = s.geo.range(s.range[0], s.range[1], part.d64).0;
            (s.sheet, far, tolerance(s))
        };
        let mut out = Vec::new();
        charged(dec, |work, dec| {
            for j in 0..self.images.len() {
                let Some(image) = &self.images[j] else {
                    continue;
                };
                let reach = margin + own + tolerance(&seen[b].part.strokes[j]);
                let y = image.sheet;
                if x[0] > y[2] + reach
                    || y[0] > x[2] + reach
                    || x[1] > y[3] + reach
                    || y[1] > x[3] + reach
                    || image.near < far - reach
                {
                    continue;
                }
                dec.check_deadline()?;
                if self.placed[j].is_none() {
                    self.placed[j] = Some(place(&self.map, image, seen, [a, b], j));
                }
                let other = self.placed[j].as_ref().expect("placed above");
                let part = &mut seen[a].part;
                cut_pair(
                    &mut part.scratch,
                    &part.sheet,
                    [&part.strokes[i], other],
                    &part.d,
                    reach,
                    (&part.fine, margin),
                    &mut out,
                    marks,
                    work,
                    dec,
                )?;
            }
            Ok(())
        })?;
        self.pierce(seen, [a, b], i, margin, &mut out, marks, dec)?;
        let cuts = Rc::new(out);
        self.cuts.insert(i, cuts.clone());
        Ok(cuts)
    }
}

impl Pair {
    /// The points where stroke `i` of the first view runs into the second
    /// part, which hides it from there on without any outline in front: parts
    /// that overlap in space, as in a press fit. Parts whose boxes only touch
    /// have none.
    #[allow(clippy::too_many_arguments)]
    fn pierce(
        &mut self,
        seen: &mut [Seen],
        [a, b]: [usize; 2],
        i: usize,
        margin: f64,
        out: &mut Vec<(PointId, Option<f64>)>,
        marks: &mut MarkLog,
        dec: &mut Decider,
    ) -> Result<(), Refusal> {
        /// Source: judgement. Boxes a stroke is tried in against each face:
        /// enough to follow a circle, few enough to cost little.
        const STEPS: usize = 16;
        let s = &seen[a].part.strokes[i];
        let wide = margin + s.fit.as_ref().map_or(0.0, |f| f.tolerance_mm);
        let [lo, hi] = s.range;
        // The stroke's own box may be flat, so it must reach inside the other
        // part's box, not overlap it by a width.
        let all = geo::box3(&s.geo, lo, hi);
        if self.bounds.is_some_and(|y| {
            (0..3).any(|k| all[1][k] <= y[0][k] + margin || all[0][k] >= y[1][k] - margin)
        }) {
            return Ok(());
        }
        let near = |x: &Box3, y: &Option<Box3>| {
            y.is_none_or(|y| (0..3).all(|k| x[1][k] >= y[0][k] - wide && x[0][k] <= y[1][k] + wide))
        };
        let at = |k: usize| lo + (hi - lo) * k as f64 / STEPS as f64;
        let steps: Vec<Box3> = (0..STEPS)
            .map(|k| geo::box3(&s.geo, at(k), at(k + 1)))
            .collect();
        let curve = s.curve;
        let mut met: Vec<SurfaceId> = Vec::new();
        for (surface, bounds) in &self.faces {
            if !met.contains(surface) && steps.iter().any(|x| near(x, bounds)) {
                met.push(*surface);
            }
        }
        for surface in met {
            dec.check_deadline()?;
            let placed = match self.surfaces.entry(surface) {
                Entry::Occupied(known) => *known.get(),
                Entry::Vacant(new) => {
                    let moved = self
                        .map
                        .surface(seen[b].part.scratch.geom().surface(surface));
                    *new.insert(seen[a].part.scratch.geom_mut().add_surface(moved))
                }
            };
            let geom = seen[a].part.scratch.geom_mut();
            let hits = intersect_curve_surface(geom, curve, placed, dec)?;
            marks.extend(&hits.marks);
            if let CurveSurface::Meets(hits) = hits.value {
                out.extend(hits.into_iter().map(|hit| (hit.point, None)));
            }
        }
        Ok(())
    }
}

/// Stroke `j` of view `b` moved into view `a`'s model, to cut with.
fn place(map: &Isometry, image: &Image, seen: &mut [Seen], [a, b]: [usize; 2], j: usize) -> Stroke {
    let source = &seen[b].part;
    let s = &source.strokes[j];
    let p = |p: &Point3| map.apply_point(p);
    let v = |v: &Vector3| map.apply_vector(v);
    let form = match &s.form {
        Form::Line { origin, dir } => Form::Line {
            origin: p(origin),
            dir: v(dir),
        },
        Form::Conic {
            center,
            normal,
            radius_sq,
            edge_on,
        } => Form::Conic {
            center: p(center),
            normal: v(normal),
            radius_sq: radius_sq.clone(),
            edge_on: *edge_on,
        },
        Form::OpenConic(open) => Form::OpenConic(open.placed(map)),
        Form::Spline => Form::Spline,
    };
    let carrier = map.curve(source.scratch.geom().curve(s.curve));
    let ends = s
        .ends
        .map(|ends| ends.map(|e| p(&source.scratch.geom().position(e))));
    let mut stroke = Stroke {
        source: s.source,
        drawn: false,
        occluder: true,
        faces: Vec::new(),
        seam: s.seam,
        fit: s.fit.clone(),
        // A parabola or hyperbola has no carrier to move: its form cuts
        // without one.
        curve: s.curve,
        form,
        axes: None,
        geo: image.geo.clone(),
        ends: None,
        anchored: s.anchored,
        closed: s.closed,
        exact_line_trim: false,
        range: s.range,
        sheet: image.sheet,
    };
    let geom = seen[a].part.scratch.geom_mut();
    if let Some(carrier) = carrier {
        stroke.curve = geom.add_curve(carrier);
    }
    stroke.ends = ends.map(|ends| ends.map(|e| geom.add_point(PointDef::Explicit(e))));
    stroke
}

/// For each piece of a stroke, the run of its part's own view it lies in.
/// Every own run starts at one of the pieces' starts: under its own point, or
/// under an equal one that took its place, which has the nearest parameter.
fn owners(parts: &[Piece], own: &[Run]) -> Vec<usize> {
    let mut starts: Vec<(usize, usize)> = own
        .iter()
        .enumerate()
        .map(|(r, run)| {
            let at = parts
                .iter()
                .position(|p| p.0 == run.piece.0)
                .unwrap_or_else(|| {
                    let gap = |k: usize| (parts[k].2 - run.piece.2).abs();
                    (0..parts.len())
                        .min_by(|&j, &k| gap(j).total_cmp(&gap(k)))
                        .expect("a stroke has a piece")
                });
            (at, r)
        })
        .collect();
    starts.sort_unstable();
    let last = starts.last().expect("a drawn stroke has a run").1;
    (0..parts.len())
        .map(|k| starts.iter().rev().find(|s| s.0 <= k).map_or(last, |s| s.1))
        .collect()
}

/// An assembly view under way.
struct Scene {
    seen: Vec<Seen>,
    bare: Vec<Bare>,
    placed: Vec<Placed>,
    pairs: BTreeMap<PairKey, Pair>,
    /// What rays into each view found, by [`sight`].
    rays: BTreeMap<(usize, Sight), bool>,
    /// Rule T1's floor for the assembly's coordinate size.
    margin: f64,
    marks: MarkLog,
    notes: Notes,
}

impl Scene {
    /// The cuts instance `b` makes on stroke `i` of instance `a`.
    fn cuts(&mut self, a: usize, b: usize, i: usize, dec: &mut Decider) -> Result<Cuts, Refusal> {
        let (Some(va), Some(vb)) = (self.placed[a].view, self.placed[b].view) else {
            return Ok(Cuts::default());
        };
        let map = self.placed[b].to_world.then(&self.placed[a].to_part);
        let key = match motion_key(&map) {
            Some(motion) => (va, vb, motion, [0, 0]),
            None => (va, vb, Vec::new(), [a, b]),
        };
        if !self.pairs.contains_key(&key) {
            let pair = Pair::new(map, &self.seen[va].part, &self.seen[vb].part, dec)?;
            self.pairs.insert(key.clone(), pair);
        }
        let pair = self.pairs.get_mut(&key).expect("inserted above");
        pair.cuts(
            &mut self.seen,
            [va, vb],
            i,
            self.margin,
            &mut self.marks,
            dec,
        )
    }

    /// What the unsupported faces of instance `b` may cover, on the sheet of
    /// instance `a`; all of an instance without a view.
    fn covers(
        &self,
        a: usize,
        va: usize,
        b: usize,
        dec: &mut Decider,
    ) -> Result<Vec<Cover>, Refusal> {
        let boxes = match self.placed[b].view {
            Some(vb) => self.seen[vb].part.cover_boxes.clone(),
            None => vec![self.placed[b].bounds],
        };
        if boxes.is_empty() {
            return Ok(Vec::new());
        }
        let map = self.placed[b].to_world.then(&self.placed[a].to_part);
        let (m, t) = motion64(&map, dec)?;
        let part = &self.seen[va].part;
        Ok(boxes
            .into_iter()
            .map(|bounds| {
                let corners =
                    geo::corners(&bounds?).map(|p| std::array::from_fn(|k| dot(m[k], p) + t[k]));
                let (flat, near) = shade(&corners, &part.sheet, part.d64, self.margin);
                let wide = [-1.0, -1.0, 1.0, 1.0].map(|x| x * self.margin);
                Some((std::array::from_fn(|k| flat[k] + wide[k]), near))
            })
            .collect())
    }

    /// Whether instance `b` hides `q`, a point of instance `a` in part
    /// coordinates.
    fn hidden(
        &mut self,
        a: usize,
        b: usize,
        q: &Point3,
        dec: &mut Decider,
    ) -> Result<bool, Refusal> {
        let Some(vb) = self.placed[b].view else {
            return Ok(false);
        };
        let world = self.placed[a].to_world.apply_point(q);
        let p = self.placed[b].to_part.apply_point(&world);
        let seen = &mut self.seen[vb];
        let part = &mut seen.part;
        let p64 = point64(&p, &part.fine, dec)?;
        if seen
            .bounds
            .is_some_and(|b| !geo::ray_meets(&b, p64, part.d64, self.margin))
        {
            return Ok(false);
        }
        let sight = sight(part, seen.bounds, &p, p64, self.margin).map(|sight| (vb, sight));
        if let Some(&known) = sight.as_ref().and_then(|sight| self.rays.get(sight)) {
            return Ok(known);
        }
        let hidden = ray::hidden(
            &mut part.scratch,
            &part.scene,
            &p,
            p64,
            &part.d,
            part.d64,
            &mut self.marks,
            &mut self.notes.numeric,
            dec,
        )?;
        if let Some(sight) = sight {
            self.rays.insert(sight, hidden);
        }
        Ok(hidden)
    }

    /// The runs of stroke `i` of instance `a` behind instance `b`, from the
    /// runs `own` it shows without it. `starts` keeps where the rays of the
    /// stroke's pieces start, by their ends.
    #[allow(clippy::too_many_arguments)]
    fn hide(
        &mut self,
        a: usize,
        va: usize,
        i: usize,
        own: &[Run],
        b: usize,
        starts: &mut Starts,
        dec: &mut Decider,
    ) -> Result<Vec<Run>, Refusal> {
        dec.check_deadline()?;
        let margin = self.margin;
        let cuts = self.cuts(a, b, i, dec)?;
        let covers = self.covers(a, va, b, dec)?;
        let part = &mut self.seen[va].part;
        let s = &part.strokes[i];
        let mut candidates: Vec<(PointId, Option<f64>)> = Vec::new();
        for &(p, residual) in cuts.iter() {
            // A cut inside a hidden run changes nothing.
            let p64 = point64(&part.scratch.geom().position(p), &part.fine, dec)?;
            if !buried(s, own, s.geo.param(p64), margin) {
                candidates.push((p, residual));
            }
        }
        let mut parts: Vec<Piece> = Vec::new();
        let mut under = Vec::new();
        let mut owner = Vec::new();
        if candidates.is_empty() && covers.is_empty() {
            parts.extend(own.iter().map(|run| run.piece));
            under.resize(own.len(), false);
            owner.extend(0..own.len());
        } else {
            let ends = own.iter().flat_map(|run| [run.piece.0, run.piece.1]);
            candidates.splice(0..0, ends.flatten().map(|p| (p, None)));
            let cuts: Vec<Cut> = settle(&mut part.scratch, s, candidates, margin, &part.fine, dec)?;
            for r in cuts.iter().filter_map(|cut| cut.2) {
                self.notes.worst = Some(self.notes.worst.map_or(r, |w| w.max(r)));
            }
            let whole = pieces(s, &cuts);
            for (piece, r) in whole.iter().zip(owners(&whole, own)) {
                split_covered(
                    &mut part.scratch,
                    s,
                    *piece,
                    (&covers, &part.sheet, part.d64, margin),
                    &mut parts,
                    &mut under,
                    dec,
                )?;
                owner.resize(parts.len(), r);
            }
        }
        let mut labels = Vec::with_capacity(parts.len());
        for ((&piece, &covered), &r) in parts.iter().zip(&under).zip(&owner) {
            let run = &own[r];
            if run.visibility == Visibility::Hidden {
                labels.push(Label::Seen(false, run.smooth));
                continue;
            }
            if covered {
                // An outline of `b` nobody found may cut this piece.
                labels.push(Label::Uncertain);
                continue;
            }
            dec.check_deadline()?;
            let known = starts.points.get(&(piece.0, piece.1)).cloned();
            let start = match known {
                Some(start) => Ok(start),
                None => {
                    let part = &mut self.seen[va].part;
                    let s = &part.strokes[i];
                    sample(&mut part.scratch, s, piece, margin, dec).and_then(|p| {
                        ray_start(
                            &mut part.scratch,
                            s,
                            (piece.2, piece.3),
                            &p,
                            &part.scene,
                            &mut starts.sides,
                            &part.d,
                            part.d64,
                            &part.fine,
                            dec,
                        )
                    })
                }
            };
            if let Ok(start) = &start {
                starts.points.insert((piece.0, piece.1), start.clone());
            }
            let hidden = match start {
                Ok(Start::Short(length)) => {
                    labels.push(Label::Short(length));
                    continue;
                }
                Ok(Start::Behind) => Ok(true),
                Ok(Start::At(q)) => self.hidden(a, b, &q, dec),
                Err(refusal) => Err(refusal),
            };
            labels.push(match hidden {
                Ok(true) => Label::Seen(false, run.smooth),
                Ok(false) if run.visibility == Visibility::Visible => Label::Seen(true, run.smooth),
                Ok(false) => Label::Uncertain,
                Err(refusal) if stops_the_view(&refusal) => return Err(refusal),
                Err(_) => Label::Uncertain,
            });
        }
        let s = &self.seen[va].part.strokes[i];
        let labels = carry_labels(&labels, s.whole(), &mut self.notes.short);
        let mut out = Vec::new();
        merge(i, s, &parts, &labels, &mut out);
        Ok(out)
    }
}

impl Scene {
    /// Pushes every stroke of instance `a`, behind the other instances.
    fn show(
        &mut self,
        a: usize,
        strokes: &mut Vec<AssemblyStroke>,
        dec: &mut Decider,
    ) -> Result<(), Refusal> {
        let Some(va) = self.placed[a].view else {
            let bare = &self.bare[self.placed[a].bare];
            let edges = bare.view.strokes.iter().zip(&bare.faces);
            strokes.extend(edges.map(|(stroke, faces)| AssemblyStroke {
                instance: a,
                faces: faces.clone(),
                stroke: stroke.clone(),
            }));
            return Ok(());
        };
        // Spent work stops this instance and no other.
        let mut spent = false;
        let margin = self.margin;
        let at = &self.placed[a].extent;
        let mut near: Vec<usize> = (0..self.placed.len())
            .filter(|&b| a != b && self.placed[b].extent.may_hide(at, margin))
            .collect();
        // Nearest the viewer first: what hides most leaves least to cut.
        near.sort_by(|&b, &c| {
            let depth = |k: usize| self.placed[k].extent.near;
            depth(c).total_cmp(&depth(b))
        });
        for i in 0..self.seen[va].part.strokes.len() {
            if !self.seen[va].part.strokes[i].drawn {
                continue;
            }
            let mut runs = self.seen[va].runs_of(i).to_vec();
            let mut starts = Starts::default();
            for &b in &near {
                let (s, frame) = (&self.seen[va].part.strokes[i], &self.placed[a].frame);
                let other = &self.placed[b].extent;
                let open = |run: &Run| run.visibility != Visibility::Hidden;
                if !runs
                    .iter()
                    .any(|r| open(r) && other.may_hide(&Extent::run(frame, s, r), margin))
                {
                    continue;
                }
                match attempt(&mut spent, dec, |dec| {
                    self.hide(a, va, i, &runs, b, &mut starts, dec)
                })? {
                    Ok(behind) => runs = behind,
                    Err(_) => {
                        for run in runs.iter_mut().filter(|r| open(r)) {
                            run.visibility = Visibility::Uncertain;
                        }
                    }
                }
            }
            let s = &self.seen[va].part.strokes[i];
            strokes.extend(runs.iter().map(|run| AssemblyStroke {
                instance: a,
                faces: s.faces.clone(),
                stroke: run.draw(s),
            }));
        }
        Ok(())
    }
}

/// Where the rays of one stroke's pieces start, by the pieces' ends, and the
/// sides of its faces (`super::edge_start`).
#[derive(Default)]
struct Starts {
    points: BTreeMap<(Option<PointId>, Option<PointId>), Start>,
    sides: BTreeMap<FaceId, f64>,
}

/// Whether the parameter `t` lies in a hidden run of `s`, clear of its ends.
fn buried(s: &Stroke, own: &[Run], t: f64, margin: f64) -> bool {
    let [lo, hi] = s.geo.whole();
    let period = if s.closed { hi - lo } else { 0.0 };
    let clear = 4.0 * slack(s, t, margin);
    own.iter()
        .filter(|run| run.visibility == Visibility::Hidden)
        .any(|run| {
            [t - period, t, t + period]
                .iter()
                .any(|t| *t > run.piece.2 + clear && *t < run.piece.3 - clear)
        })
}

/// An instance's placement in binary64. Every stroke of it is drawn there, so
/// it is found also where the allowance cannot pay for the nearest value of an
/// irrational entry.
fn placement(map: &Isometry, dec: &mut Decider) -> Result<DrawingPlacement, Refusal> {
    match unless_spent(|| DrawingPlacement::new(map, dec)) {
        Ok(found) => found,
        Err(_) => {
            dec.check_deadline_if_set()?;
            Ok(DrawingPlacement::unrefined(map))
        }
    }
}

/// Runs `run` unless the allowance is already `spent`. The inner `Err` says
/// why a step about one part or stroke gave no answer: a refusal of its own,
/// or a spent allowance, whose work goes back. A passed deadline stops the
/// view.
fn attempt<T>(
    spent: &mut bool,
    dec: &mut Decider,
    run: impl FnOnce(&mut Decider) -> Result<T, Refusal>,
) -> Result<Result<T, Refusal>, Refusal> {
    let limit = || {
        Refusal::new(
            "application.work-limit",
            "the work allowance ran out before this part's view",
        )
    };
    dec.check_deadline_if_set()?;
    if *spent {
        return Ok(Err(limit()));
    }
    match unless_spent(|| run(dec)) {
        Ok(Err(refusal)) if stops_the_view(&refusal) => Err(refusal),
        Ok(result) => Ok(result),
        Err(_) => {
            dec.check_deadline_if_set()?;
            *spent = true;
            Ok(Err(limit()))
        }
    }
}

/// Runs one step under an allowance of its own, or in the caller's.
fn under<T>(allowance: Option<u64>, run: impl FnOnce() -> T) -> T {
    match allowance {
        Some(limit) => with_operation_budget(limit, run).0,
        None => run(),
    }
}

/// Everything about `part`'s own view but the visibility of its strokes.
fn look(
    definition: PartDefinition,
    d: &Vector3,
    dec: &mut Decider,
) -> Result<Result<Seen, Refusal>, Refusal> {
    let part = attempt(&mut false, dec, |dec| {
        prepare(definition.model, definition.body, d.clone(), dec)
    })?;
    Ok(part.map(|part| {
        let boxes = part.scene.faces.iter().map(|f| f.1);
        let bounds = boxes.reduce(|a, b| Some(geo::union(a?, b?))).flatten();
        Seen {
            part,
            runs: Vec::new(),
            bounds,
        }
    }))
}

impl Seen {
    /// Classifies the part's strokes alone. Without the work for it, or where
    /// a cut refuses, every stroke is there undecided.
    fn classify(&mut self, notes: &mut Notes, dec: &mut Decider) -> Result<(), Refusal> {
        let part = &mut self.part;
        let found = attempt(&mut false, dec, |dec| resolve(part, notes, dec))?;
        self.runs = found.unwrap_or_else(|_| {
            let drawn = part.strokes.iter().enumerate().filter(|(_, s)| s.drawn);
            drawn.map(|(i, s)| undecided(i, s)).collect()
        });
        Ok(())
    }
}

/// A box of a whole body, or `None` where a face has none.
fn body_box(definition: PartDefinition, dec: &mut Decider) -> Result<Option<Box3>, Refusal> {
    let floor = tolerance::floor_minimum_mm();
    let mut all: Option<Box3> = None;
    for face in definition.model.faces_of_body(definition.body) {
        let Some(b) = hull_box(definition.model, face, None, &floor, dec)? else {
            return Ok(None);
        };
        all = Some(all.map_or(b, |a| geo::union(a, b)));
    }
    Ok(all)
}

/// Hidden-line view of placed parts seen along `direction`, which points
/// toward the viewer. The parts hide each other as well as themselves.
///
/// An instance alone gives the strokes of [`super::hidden_line_view`] on its
/// part. Where another part passes in front, a stroke is cut and each piece is
/// visible, hidden or uncertain by the same rules: exact where the curves and
/// surfaces allow it, and marked where a cut, ray or curve is binary64 or
/// fitted. A piece is hidden when the open ray from it toward the viewer meets
/// the inside of a part. A ray that only grazes parts, as one between two
/// faces that touch, leaves it visible; the outline in front of it is drawn at
/// the same place on the sheet. Where parts overlap in space, a stroke is also
/// cut where it runs into the other part; the curve the two surfaces share is
/// not drawn, because it belongs to neither.
///
/// No stroke is dropped. A stroke that cannot be decided is
/// [`Visibility::Uncertain`], and the answer carries a
/// [`super::VIEW_UNCERTAIN_MARK`] mark. A part whose own view refuses is
/// marked in [`AssemblyView::instances`]; its edges are still strokes, all
/// uncertain, without the contour generators its view would have found, and
/// everything it may cover is uncertain. Cancellation refuses the view; a
/// spent allowance does not.
///
/// Outside a caller's allowance, each part's own view, and then each instance
/// behind the others, has an allowance of `part_work` to itself, so one costly
/// part cannot starve the rest; [`crate::TARGET_BUILD_WORK`] is what one
/// part's view is held to. So is the box of a part without a view. The whole
/// call can therefore use (part views + parts without a view + instances) x
/// `part_work`, at most twice the number of instances times `part_work`:
/// 8,000M units for 200 instances at 20M.
///
/// Inside a caller's allowance everything shares that allowance instead. A
/// part or instance that runs out gives back what it spent, so the next one
/// still tries with what was left. Which strokes are then uncertain depends on
/// the order of the parts: earlier ones spend first, and work two instances
/// share, such as the cuts of one part on another, is charged to whichever
/// asks first. With allowance enough for everything the order does not
/// matter. Given-back work still takes time, which only a deadline bounds.
pub fn assembly_view(
    definitions: &[PartDefinition],
    instances: &[PartInstance],
    direction: &RVector3,
    part_work: u64,
    dec: &mut Decider,
) -> Result<Answer<AssemblyView>, QueryRefusal> {
    let allowance = (!operation_budget_active()).then_some(part_work);
    checked(definitions, instances, || {
        dec.check_deadline_if_set()?;
        if direction.is_zero() {
            return Err(Refusal::new("app.view-direction", "view direction is zero"));
        }
        // A part that is not exact is drawn from its mesh, and then every part is, so that
        // each hides the others the same way.
        let sampled = instances.iter().any(|instance| {
            let part = definitions[instance.definition];
            super::sampled::serves(part.model, part.body)
        });
        if sampled {
            return super::sampled::assembly(definitions, instances, direction, dec);
        }
        let d = direction.to_real();

        // One view for each part and each direction it is seen along.
        let mut wanted: Vec<(usize, Vector3)> = Vec::new();
        let mut uses = Vec::with_capacity(instances.len());
        for instance in instances {
            let own = instance.placement.inverse().apply_vector(&d);
            let mut found = None;
            for (k, (definition, other)) in wanted.iter().enumerate() {
                if *definition != instance.definition {
                    continue;
                }
                let same = match (own.rational_components(), other.rational_components()) {
                    (Some(a), Some(b)) => a == b,
                    // Where the two cannot be told apart for the work
                    // left, each gets a view of its own.
                    _ => attempt(&mut false, dec, |dec| {
                        sign(&own.minus(other).norm_squared(), dec)
                    })?
                    .is_ok_and(|sign| sign == 0),
                };
                if same {
                    found = Some(k);
                    break;
                }
            }
            uses.push(found.unwrap_or(wanted.len()));
            if found.is_none() {
                wanted.push((instance.definition, own));
            }
        }

        // Small parts first: one that spends the allowance then costs the
        // fewest others theirs.
        let mut order: Vec<usize> = (0..wanted.len()).collect();
        order.sort_by_key(|&k| {
            let definition = definitions[wanted[k].0];
            (definition.model.faces_of_body(definition.body).len(), k)
        });
        let mut notes = Notes::default();
        let mut views: Vec<Option<Result<Seen, Refusal>>> = wanted.iter().map(|_| None).collect();
        for &k in &order {
            let (definition, own) = &wanted[k];
            let definition = definitions[*definition];
            views[k] = Some(under(allowance, || {
                let mut view = look(definition, own, dec)?;
                // In a shared allowance every part is prepared before any
                // spends it on visibility.
                if allowance.is_some()
                    && let Ok(seen) = &mut view
                {
                    seen.classify(&mut notes, dec)?;
                }
                Ok::<_, Refusal>(view)
            })?);
        }
        if allowance.is_none() {
            for &k in &order {
                if let Some(Ok(seen)) = &mut views[k] {
                    seen.classify(&mut notes, dec)?;
                }
            }
        }
        let mut seen: Vec<Seen> = Vec::new();
        let mut bare: Vec<Bare> = Vec::new();
        // Each wanted view's index into `seen`, or into `bare` with why.
        let index: Vec<Result<usize, (usize, Refusal)>> = views
            .into_iter()
            .zip(&wanted)
            .map(
                |(view, &(definition, _))| match view.expect("every view was tried") {
                    Ok(view) => {
                        seen.push(view);
                        Ok(seen.len() - 1)
                    }
                    Err(refusal) => {
                        bare.push(Bare::new(definitions[definition]));
                        Err((bare.len() - 1, refusal))
                    }
                },
            )
            .collect();

        // Where every instance stands on the sheet.
        let d64 = unit_direction(&d, &tolerance::floor_minimum_mm(), dec)?;
        let sheet = Sheet::new(d64);
        let mut boxes: BTreeMap<usize, Option<Box3>> = BTreeMap::new();
        let mut placed = Vec::with_capacity(instances.len());
        let mut shown = Vec::with_capacity(instances.len());
        let mut size = 0.0_f64;
        for (instance, &k) in instances.iter().zip(&uses) {
            dec.check_deadline_if_set()?;
            let placement = placement(&instance.placement, dec)?;
            let (m, t) = (placement.matrix, placement.translation);
            let frame = Frame {
                axes: [sheet.e1, sheet.e2, d64]
                    .map(|e| std::array::from_fn(|c| (0..3).map(|r| m[r][c] * e[r]).sum())),
                shift: [sheet.e1, sheet.e2, d64].map(|e| dot(e, t)),
            };
            let view = index[k].as_ref().ok().copied();
            let without = index[k].as_ref().err().map_or(0, |(b, _)| *b);
            let mut bounds = None;
            let extent = match view {
                Some(v) => {
                    let part = &seen[v].part;
                    size = size.max(part.scene.size + dot(t, t).sqrt());
                    Extent::solid(&frame, part)
                }
                None => {
                    bounds = match boxes.get(&instance.definition) {
                        Some(known) => *known,
                        None => {
                            let definition = definitions[instance.definition];
                            let found = under(allowance, || {
                                attempt(&mut false, dec, |dec| body_box(definition, dec))
                            })?
                            .unwrap_or(None);
                            boxes.insert(instance.definition, found);
                            found
                        }
                    };
                    Extent::boxed(&frame, bounds)
                }
            };
            placed.push(Placed {
                view,
                bare: without,
                bounds,
                to_world: instance.placement.clone(),
                to_part: instance.placement.inverse(),
                frame,
                extent,
            });
            shown.push(match &index[k] {
                Ok(v) => InstanceView {
                    view: *v,
                    refused: None,
                    placement,
                },
                Err((b, refusal)) => InstanceView {
                    view: seen.len() + b,
                    refused: Some(refusal.clone()),
                    placement,
                },
            });
        }

        // A point carried between parts has coordinates of the assembly's
        // size in either frame, at most twice over.
        let margin = tolerance::floor_mm(&rational((2.0 * size).next_up())?)
            .to_f64_nearest()
            .next_up();
        let mut marks = MarkLog::new();
        let mut widest = margin;
        for view in &mut seen {
            marks.extend(&view.part.marks);
            let own = &mut view.part.scene.margin;
            *own = own.max(margin);
            widest = widest.max(*own);
        }
        let mut scene = Scene {
            seen,
            bare,
            placed,
            pairs: BTreeMap::new(),
            rays: BTreeMap::new(),
            margin,
            marks,
            notes,
        };
        let mut strokes = Vec::new();
        for a in 0..instances.len() {
            under(allowance, || scene.show(a, &mut strokes, dec))?;
        }

        let Scene {
            seen,
            bare,
            mut marks,
            notes,
            ..
        } = scene;
        let uncertain = strokes
            .iter()
            .filter(|s| s.stroke.visibility == Visibility::Uncertain)
            .count();
        let partial = shown.iter().any(|i| i.refused.is_some())
            || seen.iter().any(|s| !s.part.unsupported.is_empty());
        // A part with outlines that the exact view cannot find is drawn from its mesh, as
        // one part alone is. Lines left over where an allowance ran out stay undecided.
        let whole = shown.iter().all(|i| i.refused.is_none());
        // Where each part has an allowance to itself, as the application calls it, a ray
        // that spent one is no reason to leave lines undecided either.
        let unknown = seen.iter().any(|s| !s.part.unsupported.is_empty());
        if whole && (unknown || uncertain > 0 && allowance.is_some()) {
            match super::sampled::assembly(definitions, instances, direction, dec) {
                Ok(answer) if answer.value.views.iter().all(|v| v.unsupported.is_empty()) => {
                    return Ok(answer);
                }
                _ => dec.check_deadline_if_set()?,
            }
        }
        let fitted = seen
            .iter()
            .filter_map(|s| s.part.fitted_edges.clone())
            .max_by(|a, b| a.tolerance_mm.total_cmp(&b.tolerance_mm));
        notes.mark(&mut marks, widest, fitted.as_ref(), uncertain, partial)?;
        Ok(Answer::with_marks(
            AssemblyView {
                views: seen
                    .into_iter()
                    .map(|s| s.part.view(&s.runs))
                    .chain(bare.into_iter().map(|b| b.view))
                    .collect(),
                instances: shown,
                strokes,
            },
            marks,
        ))
    })
}

/// The drawing of every stroke of an assembly view, in stroke order and in
/// assembly coordinates, or why it has none. A stroke several instances share
/// is drawn once and placed.
pub fn assembly_drawing(
    view: &AssemblyView,
    dec: &mut Decider,
) -> Answered<Vec<Result<DrawnCurve, Refusal>>> {
    crate::measured(|| {
        type Key = (usize, CurveId, Option<PointId>, Option<PointId>);
        let mut known: BTreeMap<Key, Result<DrawnCurve, Refusal>> = BTreeMap::new();
        let mut marks = MarkLog::new();
        let mut out = Vec::with_capacity(view.strokes.len());
        for AssemblyStroke {
            instance, stroke, ..
        } in &view.strokes
        {
            let instance = &view.instances[*instance];
            let index = instance.view;
            let key = (index, stroke.curve, stroke.start, stroke.end);
            let drawn = match known.entry(key) {
                Entry::Occupied(drawn) => drawn.into_mut(),
                Entry::Vacant(new) => {
                    let model: &Model = &view.views[index].model;
                    let ends = (stroke.start, stroke.end);
                    new.insert(
                        match drawing_curve(model, stroke.curve, ends.0, ends.1, dec) {
                            Ok(drawn) => {
                                marks.extend(&drawn.marks);
                                Ok(drawn.value)
                            }
                            Err(refusal) if stops_the_view(&refusal) => return Err(refusal),
                            Err(refusal) => Err(refusal),
                        },
                    )
                }
            };
            out.push(drawn.clone().map(|drawn| DrawnCurve {
                curve: instance.placement.curve(&drawn.curve),
                fit: drawn.fit.or_else(|| stroke.fit.clone()),
            }));
        }
        Ok(Answer::with_marks(out, marks))
    })
}
