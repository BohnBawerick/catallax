//! Where the exact tool of a hole starts (docs/RECIPE.md section 4.3): on its
//! start face, clear of that face's lip, and not in what stands in front.

use catallax_boolean::{BoolOp, boolean, face_contains, face_reach};
use catallax_import::tolerant::edit::{EditSolid, HoleStart};
use catallax_shapes::{Line, Plane};
use catallax_topology::FaceId;

use super::*;

/// Closer than this, in millimetres, binary64 takes a place to be on a plane.
/// What is built is then settled exactly.
const ON: f64 = 1e-6;

/// A placement point is written to three or four decimals. A face this near it,
/// in millimetres, is at it.
const NEAR: f64 = 1e-3;

/// The least room, in millimetres, for a tool to start in the open.
const ROOM: f64 = 1e-3;

/// How far a tool goes above its placement point.
#[derive(Clone, Debug)]
pub enum ToolStart {
    /// Past the body: nothing stands in front of the start face.
    Beyond,
    /// To this height, which is not negative.
    Height(Real),
    /// Only as far as this leaning plane, by its outward normal.
    Behind(Plane),
}

type V = [f64; 3];

fn dot(a: V, b: V) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn less(a: V, b: V) -> V {
    std::array::from_fn(|i| a[i] - b[i])
}
fn times(a: V, s: f64) -> V {
    a.map(|x| x * s)
}
fn unit(a: V) -> V {
    times(a, 1.0 / dot(a, a).sqrt())
}
fn cross(a: V, b: V) -> V {
    std::array::from_fn(|i| {
        let (j, k) = ((i + 1) % 3, (i + 2) % 3);
        a[j] * b[k] - a[k] * b[j]
    })
}
fn point(p: &Point3) -> V {
    [&p.x, &p.y, &p.z].map(|x| x.approx().mid())
}
fn vector(v: &Vector3) -> V {
    [&v.x, &v.y, &v.z].map(|x| x.approx().mid())
}

/// The column over a hole's mouth, in binary64.
struct Column {
    p: V,
    /// The drilling direction.
    w: V,
    r: f64,
}

impl Column {
    fn of(tool: &HoleTool) -> Self {
        Self {
            p: point(&tool.point),
            w: unit(vector(&tool.axis)),
            r: tool.bands[0].radius[0].approx().hi(),
        }
    }

    /// Whether a face is away from the column to one side, or all round it.
    fn misses(&self, model: &Model, face: FaceId) -> bool {
        if let Surface::Cylinder(c) = model.geom().surface(model.face(face).surface)
            && dot(unit(vector(&c.axis)), self.w).abs() > 1.0 - 1e-12
        {
            let d = less(point(&c.origin), self.p);
            let d = less(d, times(self.w, dot(d, self.w)));
            let radius = c.radius_sq.approx().mid().max(0.0).sqrt();
            if dot(d, d).sqrt() + self.r < radius - ON {
                return true;
            }
        }
        let across = if self.w[0].abs() < 0.8 {
            [1.0, 0.0, 0.0]
        } else {
            [0.0, 1.0, 0.0]
        };
        let x = unit(cross(self.w, across));
        let y = cross(self.w, x);
        (0..16).any(|k| {
            let (sin, cos) = libm::sincos(f64::from(k) * std::f64::consts::PI / 8.0);
            let way = std::array::from_fn(|i| x[i] * cos + y[i] * sin);
            face_reach(model, face, self.p, way) < -self.r - ON
        })
    }
}

/// A flat face's plane with its outward normal.
fn plane(model: &Model, face: FaceId) -> Option<Plane> {
    match crate::distance_build::analytic_shell::outward(model, face)? {
        Surface::Plane(plane) => Some(plane),
        _ => None,
    }
}

/// How far the tool of a hole goes above its placement point.
pub fn find(
    model: &Model,
    body: BodyId,
    tool: &HoleTool,
    dec: &mut Decider,
) -> Result<ToolStart, Refusal> {
    let column = Column::of(tool);
    let up = times(column.w, -1.0);
    let over: Vec<FaceId> = model
        .faces_of_body(body)
        .into_iter()
        .filter(|face| face_reach(model, *face, column.p, up) > ON && !column.misses(model, *face))
        .collect();
    if over.is_empty() {
        return Ok(ToolStart::Beyond);
    }
    if let Some(plane) = flat_start(model, body, tool, &column, dec)? {
        let (o, n) = (point(&plane.origin), unit(vector(&plane.normal)));
        // The least height at which something may stand in front of the plane.
        let front = over
            .iter()
            .filter(|face| face_reach(model, **face, o, n) > ON)
            .map(|face| -face_reach(model, *face, column.p, column.w))
            .fold(f64::INFINITY, f64::min);
        if front == f64::INFINITY {
            return Ok(ToolStart::Beyond);
        }
        // A tool that starts in the open touches nothing where it starts.
        let lean = -dot(n, column.w);
        let lip = column.r * (1.0 - lean * lean).max(0.0).sqrt() / lean;
        let top = (dot(less(o, column.p), n) / lean + lip).max(0.0);
        if front - top > ROOM
            && let Some(height) = Rational::from_f64_exact(0.5 * (top + front))
        {
            return Ok(ToolStart::Height(Real::from(height)));
        }
        return settle(tool, &plane, dec);
    }
    let solid = EditSolid::of_model(model, body, dec)?;
    let found = solid.hole_start(column.p, column.w, column.r, dec)?;
    match found {
        HoleStart::Beyond => Ok(ToolStart::Beyond),
        HoleStart::Height(h) => Ok(ToolStart::Height(Real::from(
            Rational::from_f64_exact(h.max(0.0)).unwrap_or_else(Rational::zero),
        ))),
        HoleStart::Flush { point: o, normal } | HoleStart::Behind { point: o, normal } => {
            let own = model.faces_of_body(body).into_iter().find_map(|face| {
                let plane = plane(model, face)?;
                let n = unit(vector(&plane.normal));
                (dot(n, normal) > 1.0 - 1e-12
                    && dot(less(point(&plane.origin), o), normal).abs() <= ON)
                    .then_some(plane)
            });
            match own {
                Some(plane) => settle(tool, &plane, dec),
                None => Err(Refusal::new(
                    "hole.start-unclear",
                    "the face this hole starts on could not be found, so start it on a face",
                )),
            }
        }
    }
}

/// The start face where it is flat and within [`NEAR`] of the placement point
/// along the axis: the one the axis crosses there, proven to hold the place.
/// `None` where there is none, or where another face the hole can enter comes as
/// near, as at the bottom of a groove. The rule for every start is asked then
/// ([`EditSolid::hole_start`]).
fn flat_start(
    model: &Model,
    body: BodyId,
    tool: &HoleTool,
    column: &Column,
    dec: &mut Decider,
) -> Result<Option<Plane>, Refusal> {
    let mut level: Vec<(FaceId, Plane)> = Vec::new();
    for face in model.faces_of_body(body) {
        if let Some(plane) = plane(model, face) {
            let n = unit(vector(&plane.normal));
            let lean = -dot(n, column.w);
            let height = dot(less(point(&plane.origin), column.p), n) / lean;
            if lean > 1e-6 && height.abs() <= NEAR {
                level.push((face, plane));
            }
        }
    }
    let mut start: Option<Plane> = None;
    if !level.is_empty() {
        // Questions may add points to a model, and these are not the result's.
        let mut probe = model.clone();
        for (face, plane) in &level {
            let far =
                &plane.origin.minus(&tool.point).dot(&plane.normal) / &tool.axis.dot(&plane.normal);
            let at = tool.point.plus(&tool.axis.scaled(&far));
            if !face_contains(&mut probe, *face, &at, dec)? {
                continue;
            }
            match &start {
                Some(known) if !same(known, plane) => return Ok(None),
                _ => start = Some(plane.clone()),
            }
        }
    }
    let Some(plane) = start else {
        return Ok(None);
    };
    let n = unit(vector(&plane.normal));
    let height = dot(less(point(&plane.origin), column.p), n) / -dot(n, column.w);
    let at = less(column.p, times(column.w, height));
    let beside = model.faces_of_body(body).into_iter().any(|face| {
        let own = self::plane(model, face).is_some_and(|other| same(&plane, &other));
        !own && comes_near(model, face, at, column.w)
    });
    Ok((!beside).then_some(plane))
}

/// Whether a face that a hole along `w` can enter may come within [`NEAR`] of a
/// place.
fn comes_near(model: &Model, face: FaceId, at: V, w: V) -> bool {
    let sides = [
        [1.0, 0.0, 0.0],
        [-1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, -1.0, 0.0],
        [0.0, 0.0, 1.0],
        [0.0, 0.0, -1.0],
    ];
    if sides
        .into_iter()
        .any(|way| face_reach(model, face, at, way) < -NEAR)
    {
        return false;
    }
    // How far a place is from an axis, and how far along it.
    let about = |origin: &Point3, axis: &Vector3| {
        let (d, z) = (less(at, point(origin)), unit(vector(axis)));
        let along = dot(d, z);
        let aside = less(d, times(z, along));
        (dot(aside, aside).sqrt(), along, z)
    };
    match model.geom().surface(model.face(face).surface) {
        Surface::Plane(_) => plane(model, face).is_none_or(|plane| {
            let n = unit(vector(&plane.normal));
            dot(n, w) < -1e-6 && dot(less(at, point(&plane.origin)), n).abs() <= NEAR
        }),
        Surface::Cylinder(c) => {
            let (aside, _, z) = about(&c.origin, &c.axis);
            let radius = c.radius_sq.approx().mid().max(0.0).sqrt();
            dot(z, w).abs() < 1.0 - 1e-12 && (aside - radius).abs() <= NEAR
        }
        Surface::Cone(c) => {
            let (aside, along, _) = about(&c.apex, &c.axis);
            let slope = c.slope.approx().mid();
            along >= -NEAR && (aside - slope * along).abs() <= NEAR * slope.hypot(1.0)
        }
        Surface::Sphere(s) => {
            let (aside, along, _) = about(&s.center, &s.axis);
            (aside.hypot(along) - s.radius.approx().mid()).abs() <= NEAR
        }
        Surface::Torus(t) => {
            let (aside, along, _) = about(&t.center, &t.axis);
            let tube = (aside - t.major.approx().mid()).hypot(along);
            (tube - t.minor.approx().mid()).abs() <= NEAR
        }
        _ => true,
    }
}

fn same(a: &Plane, b: &Plane) -> bool {
    let n = unit(vector(&a.normal));
    dot(n, unit(vector(&b.normal))) > 1.0 - 1e-12
        && dot(less(point(&a.origin), point(&b.origin)), n).abs() <= 2.0 * ON
}

/// A flat start face, exactly: a height where it is square to the axis, and
/// where it is below the tool's start all over the mouth.
fn settle(tool: &HoleTool, plane: &Plane, dec: &mut Decider) -> Result<ToolStart, Refusal> {
    let column = Column::of(tool);
    let n = unit(vector(&plane.normal));
    let lean = -dot(n, column.w);
    let lip = column.r * (1.0 - lean * lean).max(0.0).sqrt() / lean;
    if dot(less(point(&plane.origin), column.p), n) / lean + lip < 0.0 {
        return Ok(ToolStart::Height(Real::zero()));
    }
    if sign(&tool.axis.cross(&plane.normal).norm_squared(), dec)? != Sign::Zero {
        return Ok(ToolStart::Behind(plane.clone()));
    }
    let height = tool.point.minus(&plane.origin).dot(&tool.axis);
    Ok(ToolStart::Height(
        if sign(&height, dec)? == Sign::Positive {
            height
        } else {
            Real::zero()
        },
    ))
}

impl HoleTool {
    /// The tool with its start where the hole's rule puts it.
    pub fn starting(mut self, start: ToolStart) -> Self {
        match start {
            ToolStart::Beyond => {}
            ToolStart::Behind(plane) => self.behind = Some(plane),
            ToolStart::Height(height) => {
                self.flat = true;
                if height.rational_ref().is_some_and(Rational::is_zero) {
                    self.bands.remove(0);
                } else {
                    self.bands[0].depth[0] = &Real::zero() - &height;
                }
            }
        }
        self
    }

    /// Takes away what lies above the placement point and in front of a
    /// leaning start plane.
    pub(super) fn behind(
        &self,
        model: &mut Model,
        body: BodyId,
        plane: &Plane,
        start: &[Origin],
        dec: &mut Decider,
    ) -> Result<BodyId, Refusal> {
        let front = self.front(model, plane, start, dec)?;
        Ok(boolean(model, body, front, BoolOp::Subtract, dec)
            .map_err(|refused| refused.refusal)?
            .body)
    }

    /// A straight body with every place of the tool above the placement point
    /// and in front of the plane, and none behind it.
    fn front(
        &self,
        model: &mut Model,
        plane: &Plane,
        start: &[Origin],
        dec: &mut Decider,
    ) -> Result<BodyId, Refusal> {
        let up = self.axis.scaled(&Real::from_i64(-1));
        // Square to the axis, the way the start plane falls.
        let lean = plane.normal.scaled(&self.axis.norm_squared()).plus(
            &self
                .axis
                .scaled(&(&Real::zero() - &plane.normal.dot(&self.axis))),
        );
        let third = lean.cross(&up);
        // Past the tool on every side. No face of it that is not on the plane
        // or level with the point survives.
        let past = |far: f64, way: &Vector3| {
            let way = vector(way);
            let far = (1.5 * far + 1.0) / dot(way, way).sqrt();
            Rational::from_f64_exact(far.ceil().max(1.0)).expect("a finite length")
        };
        let r = self.bands[0].radius[0].approx().hi();
        let wide = past(r, &lean);
        let high = past(-self.bands[0].depth[0].approx().lo(), &up);
        let deep = Real::from(past(r, &third));
        let flat = |[a, h]: &[Real; 2]| self.point.plus(&lean.scaled(a)).plus(&up.scaled(h));
        let (zero, wide, high) = (Real::zero(), Real::from(wide), Real::from(high));
        let left = &zero - &wide;
        let corners = [
            [left.clone(), zero.clone()],
            [wide.clone(), zero],
            [wide, high.clone()],
            [left, high],
        ];
        let ahead = corners
            .iter()
            .map(|q| {
                let s = flat(q).minus(&plane.origin).dot(&plane.normal);
                Ok((sign(&s, dec)?, s))
            })
            .collect::<Result<Vec<_>, Refusal>>()?;
        let mut outline: Vec<[Real; 2]> = Vec::new();
        for i in 0..4 {
            let j = (i + 1) % 4;
            if ahead[i].0 != Sign::Negative {
                outline.push(corners[i].clone());
            }
            if matches!(
                (ahead[i].0, ahead[j].0),
                (Sign::Positive, Sign::Negative) | (Sign::Negative, Sign::Positive)
            ) {
                let k = &ahead[i].1 / &(&ahead[i].1 - &ahead[j].1);
                outline.push(std::array::from_fn(|n| {
                    &corners[i][n] + &(&(&corners[j][n] - &corners[i][n]) * &k)
                }));
            }
        }
        let n = outline.len();
        let points: Vec<Point3> = [&Real::zero() - &deep, deep]
            .iter()
            .flat_map(|k| {
                outline
                    .iter()
                    .map(|q| flat(q).plus(&third.scaled(k)))
                    .collect::<Vec<_>>()
            })
            .collect();
        let vertices: Vec<_> = points
            .iter()
            .map(|p| {
                let point = model.geom_mut().add_point(PointDef::Explicit(p.clone()));
                model.add_vertex(Vertex {
                    point,
                    tolerance: None,
                })
            })
            .collect();
        // Along the first copy, along the second, and from one to the other.
        let next = |i: usize| (i + 1) % n;
        let runs = (0..n)
            .map(|i| [i, next(i)])
            .chain((0..n).map(|i| [n + i, n + next(i)]))
            .chain((0..n).map(|i| [i, n + i]));
        let edges: Vec<_> = runs
            .map(|[a, b]| {
                let curve = model.geom_mut().add_curve(Curve::Line(Line {
                    origin: points[a].clone(),
                    dir: points[b].minus(&points[a]),
                }));
                model.add_edge(Edge {
                    curve,
                    sense: Sense::Same,
                    start: Some(vertices[a]),
                    end: Some(vertices[b]),
                    tolerance: None,
                })
            })
            .collect();
        let mut faces = Vec::with_capacity(n + 2);
        let mut flat_face =
            |o: usize, normal: Vector3, reference: Vector3, row: Vec<(usize, Sense)>| {
                let row = row
                    .into_iter()
                    .map(|(e, sense)| (edges[e], sense))
                    .collect();
                faces.push(crate::extrude::face(
                    model,
                    Surface::Plane(Plane {
                        origin: points[o].clone(),
                        normal,
                        ref_dir: reference,
                    }),
                    Sense::Same,
                    vec![row],
                    None,
                    start.to_vec(),
                ));
            };
        flat_face(
            0,
            third.scaled(&Real::from_i64(-1)),
            up.clone(),
            (0..n).rev().map(|i| (i, Sense::Reversed)).collect(),
        );
        flat_face(
            n,
            third.clone(),
            up,
            (0..n).map(|i| (n + i, Sense::Same)).collect(),
        );
        for i in 0..n {
            flat_face(
                i,
                points[next(i)].minus(&points[i]).cross(&third),
                third.clone(),
                vec![
                    (i, Sense::Same),
                    (2 * n + next(i), Sense::Same),
                    (n + i, Sense::Reversed),
                    (2 * n + i, Sense::Reversed),
                ],
            );
        }
        let shell = model.add_shell(Shell { faces });
        let lump = model.add_lump(Lump {
            shells: vec![shell],
        });
        Ok(model.add_body(Body {
            kind: BodyKind::Solid,
            lumps: vec![lump],
            wires: Vec::new(),
            marks: Default::default(),
        }))
    }
}
