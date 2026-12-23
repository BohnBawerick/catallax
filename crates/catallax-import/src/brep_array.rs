//! Solids from the arrays of a USD `BrepArray` prim.
//!
//! [`BrepArray`] holds the prim's attributes as plain arrays; reading them out
//! of a USD file is the caller's work. [`solids`] rewrites each boundary
//! representation as a STEP solid and passes it to the STEP admission, so its
//! faces, edges and gaps get the checks any STEP file gets. The layout is
//! NVIDIA's public `BrepArray` schema, whose curves and surfaces follow STEP's
//! own parameters. Trim curves in face parameters (`brep:curveUv`) are not
//! needed and not taken.
//!
//! Which way a whole solid faces and whether two of them overlap take its
//! triangles, so `catallax_app::scene` checks those on top.

use std::collections::{BTreeMap, BTreeSet};

use catallax_numbers::{Decider, Refusal};

use crate::step_text::{Admitted, StepText, admit};
use crate::tolerant::opened::OpenedStep;

type P = [f64; 3];

/// The kinds a `face:surfaceType` token names.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum SurfaceKind {
    /// `BrepSurfacePlaneAPI`
    Plane,
    /// `BrepSurfaceCylinderAPI`
    Cylinder,
    /// `BrepSurfaceConeAPI`
    Cone,
    /// `BrepSurfaceSphereAPI`
    Sphere,
    /// `BrepSurfaceTorusAPI`
    Torus,
    /// `BrepSurfaceNurbAPI`
    Spline,
}

/// The kinds an `edge:curveType` token names.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum CurveKind {
    /// `BrepCurve3dLineAPI`
    Line,
    /// `BrepCurve3dCircleAPI`
    Circle,
    /// `BrepCurve3dEllipseAPI`
    Ellipse,
    /// `BrepCurve3dNurbAPI`
    Spline,
}

/// Placements packed in the order of the faces or edges that use them.
#[derive(Clone, Debug, Default)]
pub struct Frames {
    /// `origin` or `center`
    pub origin: Vec<[f64; 3]>,
    /// `axis`
    pub axis: Vec<[f64; 3]>,
    /// `refDirection`
    pub ref_direction: Vec<[f64; 3]>,
}

/// Packed `curve3d:nurb` arrays.
#[derive(Clone, Debug, Default)]
pub struct SplineCurves {
    /// `controlVertices`
    pub control_vertices: Vec<[f64; 3]>,
    /// `vertexCount`
    pub vertex_count: Vec<u32>,
    /// `order`, one more than the degree
    pub order: Vec<u32>,
    /// `knots`
    pub knots: Vec<f64>,
    /// `weights`; empty when every weight is one
    pub weights: Vec<f64>,
}

/// Packed `surface:nurb` arrays. Control vertices run along v first.
#[derive(Clone, Debug, Default)]
pub struct SplineSurfaces {
    /// `controlVertices`
    pub control_vertices: Vec<[f64; 3]>,
    /// `uVertexCount`
    pub u_vertex_count: Vec<u32>,
    /// `vVertexCount`
    pub v_vertex_count: Vec<u32>,
    /// `uOrder`
    pub u_order: Vec<u32>,
    /// `vOrder`
    pub v_order: Vec<u32>,
    /// `uKnots`
    pub u_knots: Vec<f64>,
    /// `vKnots`
    pub v_knots: Vec<f64>,
    /// `weights`; empty when every weight is one
    pub weights: Vec<f64>,
}

/// The attributes of one `BrepArray` prim, each field named for its attribute.
/// One prim can hold several boundary representations; their entities are
/// packed one after the other, and every index counts from the prim's start.
#[derive(Clone, Debug, Default)]
pub struct BrepArray {
    /// `brep:regionCount`
    pub region_count: Vec<u32>,
    /// `region:shellCount`, the outer shell first
    pub region_shell_count: Vec<u32>,
    /// `region:type`: whether each region is a `solidRegion`
    pub region_solid: Vec<bool>,
    /// `shell:faceuseCount`
    pub shell_faceuse_count: Vec<u32>,
    /// `shell:wireEdgeCount`; empty when no shell has loose edges
    pub shell_wire_edge_count: Vec<u32>,
    /// `faceuse:faceIndex`
    pub faceuse_face: Vec<u32>,
    /// `faceuse:orientationType`: whether each is `same`
    pub faceuse_same: Vec<bool>,
    /// `face:loopCount`
    pub face_loop_count: Vec<u32>,
    /// `face:surfaceType`
    pub face_surface: Vec<SurfaceKind>,
    /// `loop:edgeuseCount`
    pub loop_edgeuse_count: Vec<u32>,
    /// `loop:vertexIndex`
    pub loop_vertex: Vec<u32>,
    /// `edgeuse:edgeIndex`
    pub edgeuse_edge: Vec<u32>,
    /// `edgeuse:orientationType`: whether each is `same`
    pub edgeuse_same: Vec<bool>,
    /// `edge:curveType`
    pub edge_curve: Vec<CurveKind>,
    /// `edge:range`, two values per edge
    pub edge_range: Vec<f64>,
    /// `edge:vertexIndices`
    pub edge_vertices: Vec<[u32; 2]>,
    /// `brep:vertexPoint:point:position`
    pub vertices: Vec<[f64; 3]>,
    /// `brep:surface:plane`
    pub planes: Frames,
    /// `brep:surface:cylinder`
    pub cylinders: Frames,
    /// `brep:surface:cylinder:radius`
    pub cylinder_radius: Vec<f64>,
    /// `brep:surface:cone`
    pub cones: Frames,
    /// `brep:surface:cone:radius`
    pub cone_radius: Vec<f64>,
    /// `brep:surface:cone:semiAngle`, in radians
    pub cone_semi_angle: Vec<f64>,
    /// `brep:surface:sphere`
    pub spheres: Frames,
    /// `brep:surface:sphere:radius`
    pub sphere_radius: Vec<f64>,
    /// `brep:surface:torus`
    pub tori: Frames,
    /// `brep:surface:torus:majorRadius`
    pub torus_major: Vec<f64>,
    /// `brep:surface:torus:minorRadius`
    pub torus_minor: Vec<f64>,
    /// `brep:surface:nurb`
    pub spline_surfaces: SplineSurfaces,
    /// `brep:edge3dLine:curve3d:line:origin`
    pub line_origin: Vec<[f64; 3]>,
    /// `brep:edge3dLine:curve3d:line:direction`
    pub line_direction: Vec<[f64; 3]>,
    /// `brep:edge3dCircle:curve3d:circle`
    pub circles: Frames,
    /// `brep:edge3dCircle:curve3d:circle:radius`
    pub circle_radius: Vec<f64>,
    /// `brep:edge3dEllipse:curve3d:ellipse`
    pub ellipses: Frames,
    /// `brep:edge3dEllipse:curve3d:ellipse:xRadius`
    pub ellipse_x_radius: Vec<f64>,
    /// `brep:edge3dEllipse:curve3d:ellipse:yRadius`
    pub ellipse_y_radius: Vec<f64>,
    /// `brep:edge3dNurb:curve3d:nurb`
    pub spline_curves: SplineCurves,
}

/// One boundary representation as a checked solid.
#[derive(Debug)]
pub struct BrepSolid {
    /// The solid as a STEP file in millimetres, for an `import_step` step. It
    /// holds one solid per solid region.
    pub step: Vec<u8>,
    /// Its SHA-256.
    pub sha256: String,
    /// The checked opening of `step`; every body in it is a solid.
    pub opened: OpenedStep,
    /// Whether an `import_step` step takes it, so that features can follow.
    /// [`solids`] sets it for one exact solid only; `catallax_app::scene` asks
    /// the importer about the others.
    pub takes_features: bool,
    /// Each face's key in the imported solid, the `key` of its `imported`
    /// origin, with its index in the prim's face arrays. A face between two
    /// solid regions appears once for each.
    pub faces: Vec<(String, u32)>,
    /// What the solid leaves out, in plain words.
    pub skipped: Vec<String>,
}

fn refuse(code: &'static str, detail: impl Into<String>) -> Refusal {
    Refusal::new(code, detail)
}

fn size(what: &str) -> Refusal {
    refuse(
        "brep-array.size",
        format!("the {what} array does not have the length the other arrays need"),
    )
}

/// The ranges that consecutive counts cut a packed array of `total` into.
fn spans(
    counts: impl IntoIterator<Item = usize>,
    total: usize,
    what: &str,
) -> Result<Vec<std::ops::Range<usize>>, Refusal> {
    let mut at = 0usize;
    let mut out = Vec::new();
    for n in counts {
        let end = at.checked_add(n).filter(|&e| e <= total);
        let end = end.ok_or_else(|| size(what))?;
        out.push(at..end);
        at = end;
    }
    if at == total {
        Ok(out)
    } else {
        Err(size(what))
    }
}

fn cut(counts: &[u32], total: usize, what: &str) -> Result<Vec<std::ops::Range<usize>>, Refusal> {
    spans(counts.iter().map(|&n| n as usize), total, what)
}

fn length(got: usize, want: usize, what: &str) -> Result<(), Refusal> {
    if got == want { Ok(()) } else { Err(size(what)) }
}

/// Each entry's position among the entries of its own kind, and how many of
/// each kind there are.
fn ranks<K: Copy + Ord>(kinds: &[K]) -> (Vec<usize>, BTreeMap<K, usize>) {
    let mut seen = BTreeMap::new();
    let ranks = kinds
        .iter()
        .map(|&k| {
            let n = seen.entry(k).or_insert(0);
            *n += 1;
            *n - 1
        })
        .collect();
    (ranks, seen)
}

struct Splines {
    poles: Vec<std::ops::Range<usize>>,
    knots: Vec<std::ops::Range<usize>>,
}

/// One boundary representation as STEP.
struct Written {
    step: Vec<u8>,
    /// Each face's key and its index in the prim.
    faces: Vec<(String, u32)>,
    skipped: Vec<String>,
}

/// The arrays with every length and index checked and every packed range found.
struct Layout<'a> {
    a: &'a BrepArray,
    scale: f64,
    regions: Vec<std::ops::Range<usize>>,
    shells: Vec<std::ops::Range<usize>>,
    faceuses: Vec<std::ops::Range<usize>>,
    loops: Vec<std::ops::Range<usize>>,
    edgeuses: Vec<std::ops::Range<usize>>,
    face_rank: Vec<usize>,
    edge_rank: Vec<usize>,
    curves: Splines,
    surface_poles: Vec<std::ops::Range<usize>>,
    surface_u: Vec<std::ops::Range<usize>>,
    surface_v: Vec<std::ops::Range<usize>>,
    /// Whether each face bounds a solid region.
    in_solid: Vec<bool>,
    /// Whether each face bounds any region.
    named: Vec<bool>,
}

fn spline_order(order: u32, count: u32) -> bool {
    order >= 2 && order <= count
}

impl<'a> Layout<'a> {
    fn new(a: &'a BrepArray, scale: f64) -> Result<Self, Refusal> {
        let faces = a.face_surface.len();
        let edges = a.edge_curve.len();
        length(
            a.region_solid.len(),
            a.region_shell_count.len(),
            "region:type",
        )?;
        length(
            a.faceuse_same.len(),
            a.faceuse_face.len(),
            "faceuse:orientationType",
        )?;
        length(a.face_loop_count.len(), faces, "face:loopCount")?;
        length(
            a.loop_vertex.len(),
            a.loop_edgeuse_count.len(),
            "loop:vertexIndex",
        )?;
        length(
            a.edgeuse_same.len(),
            a.edgeuse_edge.len(),
            "edgeuse:orientationType",
        )?;
        length(a.edge_vertices.len(), edges, "edge:vertexIndices")?;
        length(a.edge_range.len(), 2 * edges, "edge:range")?;
        if !a.shell_wire_edge_count.is_empty() {
            let shells = a.shell_faceuse_count.len();
            length(a.shell_wire_edge_count.len(), shells, "shell:wireEdgeCount")?;
        }
        let (face_rank, surfaces) = ranks(&a.face_surface);
        let (edge_rank, curves) = ranks(&a.edge_curve);
        let frames = |f: &Frames, n: usize, what: &str| -> Result<(), Refusal> {
            length(f.origin.len(), n, &format!("{what} origin"))?;
            length(f.axis.len(), n, &format!("{what} axis"))?;
            length(f.ref_direction.len(), n, &format!("{what} refDirection"))
        };
        let of = |k| surfaces.get(&k).copied().unwrap_or(0);
        frames(&a.planes, of(SurfaceKind::Plane), "plane")?;
        frames(&a.cylinders, of(SurfaceKind::Cylinder), "cylinder")?;
        length(
            a.cylinder_radius.len(),
            of(SurfaceKind::Cylinder),
            "cylinder radius",
        )?;
        frames(&a.cones, of(SurfaceKind::Cone), "cone")?;
        length(a.cone_radius.len(), of(SurfaceKind::Cone), "cone radius")?;
        length(
            a.cone_semi_angle.len(),
            of(SurfaceKind::Cone),
            "cone semiAngle",
        )?;
        frames(&a.spheres, of(SurfaceKind::Sphere), "sphere")?;
        length(
            a.sphere_radius.len(),
            of(SurfaceKind::Sphere),
            "sphere radius",
        )?;
        frames(&a.tori, of(SurfaceKind::Torus), "torus")?;
        length(
            a.torus_major.len(),
            of(SurfaceKind::Torus),
            "torus majorRadius",
        )?;
        length(
            a.torus_minor.len(),
            of(SurfaceKind::Torus),
            "torus minorRadius",
        )?;
        let of = |k| curves.get(&k).copied().unwrap_or(0);
        length(a.line_origin.len(), of(CurveKind::Line), "line origin")?;
        length(
            a.line_direction.len(),
            of(CurveKind::Line),
            "line direction",
        )?;
        frames(&a.circles, of(CurveKind::Circle), "circle")?;
        length(
            a.circle_radius.len(),
            of(CurveKind::Circle),
            "circle radius",
        )?;
        frames(&a.ellipses, of(CurveKind::Ellipse), "ellipse")?;
        length(
            a.ellipse_x_radius.len(),
            of(CurveKind::Ellipse),
            "ellipse xRadius",
        )?;
        length(
            a.ellipse_y_radius.len(),
            of(CurveKind::Ellipse),
            "ellipse yRadius",
        )?;

        let index = |ids: &[u32], n: usize, what: &str| {
            if ids.iter().all(|&i| (i as usize) < n) {
                Ok(())
            } else {
                Err(refuse(
                    "brep-array.index",
                    format!("the {what} array points past the end of what it indexes"),
                ))
            }
        };
        index(&a.faceuse_face, faces, "faceuse:faceIndex")?;
        index(&a.edgeuse_edge, edges, "edgeuse:edgeIndex")?;
        index(
            a.edge_vertices.as_flattened(),
            a.vertices.len(),
            "edge:vertexIndices",
        )?;

        // A face has two sides, each the boundary of one region.
        let mut sides = vec![[false; 2]; faces];
        for (&f, &same) in a.faceuse_face.iter().zip(&a.faceuse_same) {
            if std::mem::replace(&mut sides[f as usize][usize::from(same)], true) {
                return Err(refuse(
                    "brep-array.face-uses",
                    format!("face {f} is used twice the same way round"),
                ));
            }
        }

        let c = &a.spline_curves;
        length(
            c.vertex_count.len(),
            of(CurveKind::Spline),
            "curve vertexCount",
        )?;
        length(c.order.len(), c.vertex_count.len(), "curve order")?;
        let s = &a.spline_surfaces;
        let patches = surfaces.get(&SurfaceKind::Spline).copied().unwrap_or(0);
        for (got, what) in [
            (&s.u_vertex_count, "surface uVertexCount"),
            (&s.v_vertex_count, "surface vVertexCount"),
            (&s.u_order, "surface uOrder"),
            (&s.v_order, "surface vOrder"),
        ] {
            length(got.len(), patches, what)?;
        }
        for (weights, poles) in [
            (&c.weights, c.control_vertices.len()),
            (&s.weights, s.control_vertices.len()),
        ] {
            if !weights.is_empty() {
                length(weights.len(), poles, "weights")?;
            }
        }
        let orders = [
            (&c.order, &c.vertex_count),
            (&s.u_order, &s.u_vertex_count),
            (&s.v_order, &s.v_vertex_count),
        ];
        for (order, count) in orders {
            if !order.iter().zip(count).all(|(&o, &n)| spline_order(o, n)) {
                return Err(refuse(
                    "brep-array.order",
                    "a spline's order must be at least two and at most its number of control vertices",
                ));
            }
        }
        let knots = |count: &[u32], order: &[u32], knots: &[f64], what: &str| {
            let counts = count
                .iter()
                .zip(order)
                .map(|(&n, &k)| n as usize + k as usize);
            let spans = spans(counts, knots.len(), what)?;
            let rising = spans
                .iter()
                .all(|r| knots[r.clone()].windows(2).all(|w| w[0] <= w[1]));
            if rising {
                Ok(spans)
            } else {
                Err(refuse(
                    "brep-array.knots",
                    format!("the {what} array has knots that fall"),
                ))
            }
        };
        let lengths = [
            a.vertices.as_flattened(),
            a.planes.origin.as_flattened(),
            a.cylinders.origin.as_flattened(),
            a.cones.origin.as_flattened(),
            a.spheres.origin.as_flattened(),
            a.tori.origin.as_flattened(),
            a.line_origin.as_flattened(),
            a.circles.origin.as_flattened(),
            a.ellipses.origin.as_flattened(),
            c.control_vertices.as_flattened(),
            s.control_vertices.as_flattened(),
            &a.cone_radius,
        ];
        let directions = [
            a.planes.axis.as_flattened(),
            a.planes.ref_direction.as_flattened(),
            a.cylinders.axis.as_flattened(),
            a.cylinders.ref_direction.as_flattened(),
            a.cones.axis.as_flattened(),
            a.cones.ref_direction.as_flattened(),
            a.spheres.axis.as_flattened(),
            a.spheres.ref_direction.as_flattened(),
            a.tori.axis.as_flattened(),
            a.tori.ref_direction.as_flattened(),
            a.line_direction.as_flattened(),
            a.circles.axis.as_flattened(),
            a.circles.ref_direction.as_flattened(),
            a.ellipses.axis.as_flattened(),
            a.ellipses.ref_direction.as_flattened(),
        ];
        let plain = [
            a.edge_range.as_slice(),
            &a.cone_semi_angle,
            &c.knots,
            &s.u_knots,
            &s.v_knots,
        ];
        let radii = [
            a.cylinder_radius.as_slice(),
            &a.sphere_radius,
            &a.torus_major,
            &a.torus_minor,
            &a.circle_radius,
            &a.ellipse_x_radius,
            &a.ellipse_y_radius,
        ];
        let weights = [c.weights.as_slice(), &s.weights];
        // Lengths are checked in millimetres, as they are written.
        let mm = |x: &f64| x * scale;
        let all = |arrays: &[&[f64]], holds: &dyn Fn(&f64) -> bool| {
            arrays.iter().copied().flatten().all(holds)
        };
        if !(all(&lengths, &|x| mm(x).is_finite())
            // Products of two directions stay finite too.
            && all(&directions, &|x| x.abs() <= 1e100)
            && all(&plain, &|x| x.is_finite())
            && all(&radii, &|x| mm(x).is_finite() && mm(x) > 0.0)
            && all(&weights, &|x| x.is_finite() && *x > 0.0))
        {
            return Err(refuse(
                "brep-array.number",
                "a coordinate is not finite or too large, or a radius or weight is not positive",
            ));
        }
        let nets = s
            .u_vertex_count
            .iter()
            .zip(&s.v_vertex_count)
            .map(|(&u, &v)| (u as usize).saturating_mul(v as usize));
        let shells = cut(
            &a.region_shell_count,
            a.shell_faceuse_count.len(),
            "shell:faceuseCount",
        )?;
        let faceuses = cut(
            &a.shell_faceuse_count,
            a.faceuse_face.len(),
            "faceuse:faceIndex",
        )?;
        let mut in_solid = vec![false; faces];
        for (shells, _) in shells
            .iter()
            .zip(&a.region_solid)
            .filter(|(_, solid)| **solid)
        {
            for at in faceuses[shells.clone()].iter().cloned().flatten() {
                in_solid[a.faceuse_face[at] as usize] = true;
            }
        }
        Ok(Self {
            regions: cut(
                &a.region_count,
                a.region_shell_count.len(),
                "region:shellCount",
            )?,
            shells,
            faceuses,
            loops: cut(
                &a.face_loop_count,
                a.loop_edgeuse_count.len(),
                "loop:edgeuseCount",
            )?,
            edgeuses: cut(
                &a.loop_edgeuse_count,
                a.edgeuse_edge.len(),
                "edgeuse:edgeIndex",
            )?,
            face_rank,
            edge_rank,
            curves: Splines {
                poles: cut(
                    &c.vertex_count,
                    c.control_vertices.len(),
                    "curve controlVertices",
                )?,
                knots: knots(&c.vertex_count, &c.order, &c.knots, "curve knots")?,
            },
            surface_poles: spans(nets, s.control_vertices.len(), "surface controlVertices")?,
            surface_u: knots(&s.u_vertex_count, &s.u_order, &s.u_knots, "surface uKnots")?,
            surface_v: knots(&s.v_vertex_count, &s.v_order, &s.v_knots, "surface vKnots")?,
            in_solid,
            named: sides.iter().map(|side| side[0] || side[1]).collect(),
            a,
            scale,
        })
    }

    fn point(&self, p: P) -> P {
        p.map(|x| x * self.scale)
    }

    fn placement(&self, w: &mut StepText, f: &Frames, i: usize) -> u32 {
        w.placement(self.point(f.origin[i]), f.axis[i], f.ref_direction[i])
    }

    /// An edge that is one point, such as the pole of a sphere.
    fn is_point(&self, e: usize) -> bool {
        let [start, end] = self.a.edge_vertices[e];
        if start != end || self.a.edge_curve[e] != CurveKind::Spline {
            return false;
        }
        let poles =
            &self.a.spline_curves.control_vertices[self.curves.poles[self.edge_rank[e]].clone()];
        poles
            .iter()
            .all(|p| (0..3).all(|i| (p[i] - poles[0][i]).abs() * self.scale < 1e-7))
    }

    fn curve(&self, w: &mut StepText, e: usize) -> u32 {
        let (a, i) = (self.a, self.edge_rank[e]);
        match a.edge_curve[e] {
            CurveKind::Line => w.line(self.point(a.line_origin[i]), a.line_direction[i]),
            CurveKind::Circle => w.circle(
                self.point(a.circles.origin[i]),
                a.circles.axis[i],
                a.circles.ref_direction[i],
                a.circle_radius[i] * self.scale,
            ),
            CurveKind::Ellipse => {
                let (x, y) = (a.ellipse_x_radius[i], a.ellipse_y_radius[i]);
                let (axis, first) = (a.ellipses.axis[i], a.ellipses.ref_direction[i]);
                // STEP readers expect the longer axis first; the direction of
                // travel does not change when the axes trade places.
                let (first, x, y) = if x >= y {
                    (first, x, y)
                } else {
                    let across = [
                        axis[1] * first[2] - axis[2] * first[1],
                        axis[2] * first[0] - axis[0] * first[2],
                        axis[0] * first[1] - axis[1] * first[0],
                    ];
                    (across, y, x)
                };
                w.ellipse(
                    self.point(a.ellipses.origin[i]),
                    axis,
                    first,
                    x * self.scale,
                    y * self.scale,
                )
            }
            CurveKind::Spline => {
                let c = &a.spline_curves;
                let range = self.curves.poles[i].clone();
                let poles: Vec<P> = c.control_vertices[range.clone()]
                    .iter()
                    .map(|&p| self.point(p))
                    .collect();
                let weights = uneven(&c.weights, range);
                w.spline(&poles, &c.knots[self.curves.knots[i].clone()], weights)
            }
        }
    }

    fn surface(&self, w: &mut StepText, f: usize, corners: &[P]) -> u32 {
        let (a, i) = (self.a, self.face_rank[f]);
        let mm = |x: f64| StepText::number(x * self.scale);
        match a.face_surface[f] {
            SurfaceKind::Plane => w.plane(
                self.point(a.planes.origin[i]),
                a.planes.axis[i],
                a.planes.ref_direction[i],
                corners,
            ),
            SurfaceKind::Cylinder => {
                let p = self.placement(w, &a.cylinders, i);
                w.add(&format!(
                    "CYLINDRICAL_SURFACE('',#{p},{})",
                    mm(a.cylinder_radius[i])
                ))
            }
            SurfaceKind::Cone => {
                let (angle, radius) = (a.cone_semi_angle[i], mm(a.cone_radius[i]));
                if angle == 0.0 {
                    let p = self.placement(w, &a.cones, i);
                    return w.add(&format!("CYLINDRICAL_SURFACE('',#{p},{radius})"));
                }
                // STEP cones open along their axis.
                let axis = a.cones.axis[i].map(|x| x * angle.signum());
                let p = w.placement(
                    self.point(a.cones.origin[i]),
                    axis,
                    a.cones.ref_direction[i],
                );
                w.add(&format!(
                    "CONICAL_SURFACE('',#{p},{radius},{})",
                    angle.abs()
                ))
            }
            SurfaceKind::Sphere => {
                let p = self.placement(w, &a.spheres, i);
                w.add(&format!(
                    "SPHERICAL_SURFACE('',#{p},{})",
                    mm(a.sphere_radius[i])
                ))
            }
            SurfaceKind::Torus => {
                let p = self.placement(w, &a.tori, i);
                w.add(&format!(
                    "TOROIDAL_SURFACE('',#{p},{},{})",
                    mm(a.torus_major[i]),
                    mm(a.torus_minor[i])
                ))
            }
            SurfaceKind::Spline => {
                let s = &a.spline_surfaces;
                let range = self.surface_poles[i].clone();
                let across = s.v_vertex_count[i] as usize;
                let poles: Vec<P> = s.control_vertices[range.clone()]
                    .iter()
                    .map(|&p| self.point(p))
                    .collect();
                let rows: Vec<&[P]> = poles.chunks(across).collect();
                let weights = uneven(&s.weights, range).map(|w| w.chunks(across).collect());
                w.spline_surface(
                    &rows,
                    [
                        &s.u_knots[self.surface_u[i].clone()],
                        &s.v_knots[self.surface_v[i].clone()],
                    ],
                    weights,
                )
            }
        }
    }

    fn write(&self, brep: usize, dec: &mut Decider) -> Result<Written, Refusal> {
        let a = self.a;
        let mut w = StepText::new("solid from a USD BrepArray");
        let mut solids = Vec::new();
        let mut names = Vec::new();
        let mut wires = 0u64;
        // Faces that bound no solid region and so are left out.
        let mut sheets: BTreeSet<usize> = BTreeSet::new();
        if brep + 1 == self.regions.len() {
            sheets.extend((0..self.named.len()).filter(|&f| !self.named[f]));
        }
        for region in self.regions[brep].clone() {
            for shell in self.shells[region].clone() {
                wires += u64::from(a.shell_wire_edge_count.get(shell).copied().unwrap_or(0));
            }
            if !a.region_solid[region] {
                for at in self.faceuses[self.shells[region].clone()]
                    .iter()
                    .cloned()
                    .flatten()
                {
                    let f = a.faceuse_face[at] as usize;
                    if !self.in_solid[f] {
                        sheets.insert(f);
                    }
                }
                continue;
            }
            // How often the region's outside runs along each edge, and against it.
            let mut runs: BTreeMap<usize, [u32; 2]> = BTreeMap::new();
            // Solids share no entities, so each has its own vertices and edges.
            let mut vertices: BTreeMap<u32, u32> = BTreeMap::new();
            let mut edges: BTreeMap<usize, u32> = BTreeMap::new();
            let mut used = BTreeMap::new();
            let mut shells: Vec<Vec<u32>> = Vec::new();
            for shell in self.shells[region].clone() {
                let mut faces = Vec::new();
                for at in self.faceuses[shell].clone() {
                    let f = a.faceuse_face[at] as usize;
                    if used.insert(f, ()).is_some() {
                        return Err(refuse(
                            "brep-array.sheet",
                            format!("face {f} has the same solid on both sides"),
                        ));
                    }
                    // The region lies on one side of the face; the solid's
                    // outside is the other.
                    let outward = !a.faceuse_same[at];
                    let spline = a.face_surface[f] == SurfaceKind::Spline;
                    let poles = poles_in(spline, &self.surface_poles, self.face_rank[f]);
                    dec.charge_work(ENTITY_WORK * (poles + 1))?;
                    let mut corners = Vec::new();
                    let mut bounds = Vec::new();
                    for lp in self.loops[f].clone() {
                        let mut uses = Vec::new();
                        for use_ in self.edgeuses[lp].clone() {
                            let e = a.edgeuse_edge[use_] as usize;
                            if self.is_point(e) {
                                continue;
                            }
                            runs.entry(e).or_default()
                                [usize::from(a.edgeuse_same[use_] == outward)] += 1;
                            let ends = a.edge_vertices[e];
                            corners.extend(ends.map(|v| self.point(a.vertices[v as usize])));
                            let edge = match edges.get(&e) {
                                Some(&edge) => edge,
                                None => {
                                    let spline = a.edge_curve[e] == CurveKind::Spline;
                                    let poles =
                                        poles_in(spline, &self.curves.poles, self.edge_rank[e]);
                                    dec.charge_work(ENTITY_WORK * (poles + 1))?;
                                    let ends = ends.map(|v| {
                                        *vertices.entry(v).or_insert_with(|| {
                                            w.vertex(self.point(a.vertices[v as usize]))
                                        })
                                    });
                                    let along = a.edge_range[2 * e] <= a.edge_range[2 * e + 1];
                                    let curve = self.curve(&mut w, e);
                                    let edge = w.edge(ends, curve, along);
                                    edges.insert(e, edge);
                                    edge
                                }
                            };
                            uses.push((edge, a.edgeuse_same[use_]));
                        }
                        if uses.is_empty() {
                            let v = match self.edgeuses[lp].clone().next() {
                                Some(use_) => a.edge_vertices[a.edgeuse_edge[use_] as usize][0],
                                None => a.loop_vertex[lp],
                            };
                            let Some(&p) = a.vertices.get(v as usize) else {
                                return Err(refuse(
                                    "brep-array.index",
                                    "the loop:vertexIndex array points past the end of what it indexes",
                                ));
                            };
                            let v = *vertices.entry(v).or_insert_with(|| w.vertex(self.point(p)));
                            bounds.push(w.point_bound(v));
                            continue;
                        }
                        // Loops run around the surface's normal, and a solid's
                        // around the outside.
                        if !outward {
                            uses.reverse();
                            for (_, same) in &mut uses {
                                *same = !*same;
                            }
                        }
                        bounds.push(w.bound(&uses));
                    }
                    if bounds.is_empty() {
                        return Err(refuse(
                            "brep-array.loops",
                            format!("face {f} has no boundary"),
                        ));
                    }
                    let surface = self.surface(&mut w, f, &corners);
                    let name = format!("face-{f}");
                    let face = w.face(&name, &bounds, surface, outward);
                    faces.push(face);
                    names.push((format!("#{face}"), f as u32));
                }
                shells.push(faces);
            }
            if shells.iter().any(Vec::is_empty) {
                return Err(refuse(
                    "brep-array.shell",
                    "a solid region has a shell with no faces",
                ));
            }
            for (e, [against, along]) in runs {
                if against + along == 1 {
                    return Err(refuse(
                        "brep-array.not-solid",
                        format!("its faces do not close into a solid: only one meets edge {e}"),
                    ));
                }
                if against != along {
                    return Err(refuse(
                        "brep-array.inside-out",
                        format!("the faces that meet at edge {e} do not face the same way"),
                    ));
                }
            }
            let Some((outer, cavities)) = shells.split_first() else {
                return Err(refuse("brep-array.shell", "a solid region has no shell"));
            };
            let name = format!("solid-{}", solids.len() + 1);
            solids.push(w.solid(&name, outer, cavities));
        }
        if solids.is_empty() {
            return Err(refuse(
                "brep-array.no-solid",
                "it holds surfaces but no solid region",
            ));
        }
        let mut skipped = Vec::new();
        if wires > 0 {
            skipped.push(format!("{wires} loose edges"));
        }
        if !sheets.is_empty() {
            let list: Vec<String> = sheets.iter().map(usize::to_string).collect();
            skipped.push(match &list[..] {
                [one] => format!("face {one}, which bounds no solid"),
                _ => format!("faces {}, which bound no solid", list.join(", ")),
            });
        }
        Ok(Written {
            step: w.finish(&solids),
            faces: names,
            skipped,
        })
    }
}

/// Work units for one written entity or control vertex, so that the allowance
/// also bounds the size of the file.
const ENTITY_WORK: u64 = 16;

/// Control vertices a curve or surface writes out, given its rank in its kind.
fn poles_in(spline: bool, packed: &[std::ops::Range<usize>], rank: usize) -> u64 {
    if spline { packed[rank].len() as u64 } else { 0 }
}

/// The weights in `range` when they are not all one.
fn uneven(weights: &[f64], range: std::ops::Range<usize>) -> Option<&[f64]> {
    let weights = weights.get(range)?;
    let one = weights.iter().all(|w| w.total_cmp(&1.0).is_eq());
    (!one).then_some(weights)
}

/// Turns every boundary representation of the prim into a checked solid.
///
/// The outer refusal is for arrays that do not fit together. Each inner one is
/// for one boundary representation, so the others still come through:
/// `brep-array.no-solid` when it has no solid region, `brep-array.sheet` when a
/// face has the same solid on both sides, `brep-array.inside-out` when
/// neighbouring faces face opposite ways, and `brep-array.not-solid` when its
/// faces do not pass the checks.
pub fn solids(
    array: &BrepArray,
    millimetres_per_unit: f64,
    dec: &mut Decider,
) -> Result<Vec<Result<BrepSolid, Refusal>>, Refusal> {
    if !(millimetres_per_unit.is_finite() && millimetres_per_unit > 0.0) {
        return Err(refuse(
            "brep-array.units",
            "the units must be a positive length",
        ));
    }
    let layout = Layout::new(array, millimetres_per_unit)?;
    (0..layout.regions.len())
        .map(|brep| {
            dec.charge_work(array.edgeuse_edge.len() as u64 + 1)?;
            let Written {
                step,
                faces,
                skipped,
            } = match layout.write(brep, dec) {
                Ok(written) => written,
                Err(refusal) if refusal.code.starts_with("numbers.") => return Err(refusal),
                Err(refusal) => return Ok(Err(refusal)),
            };
            Ok(match admit(&step, dec)? {
                Ok(Admitted {
                    sha256,
                    opened,
                    takes_features,
                }) => Ok(BrepSolid {
                    step,
                    sha256,
                    opened,
                    takes_features,
                    faces,
                    skipped,
                }),
                Err(why) => Err(refuse("brep-array.not-solid", why)),
            })
        })
        .collect()
}
