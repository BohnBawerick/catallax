//! An IGES file's solids as STEP text, so that they open as a STEP file's do:
//! a solid whose corners and edges miss their faces within a tolerance opens
//! within it. Strict reading ([`crate::read_iges`]) takes only an exact one.
//!
//! Every number is the file's own, in millimetres: an exact decimal where it
//! has one, and otherwise the nearest binary64.

use std::collections::BTreeMap;
use std::fmt::Write as _;

use catallax_numbers::{Decider, Rational};

use crate::step_text::{StepText, list};
use crate::{Curve, Face, ImportRefusal, Placement, Solid, Surface, SurfaceModel, Vec3, Vertex};

/// The solids of an IGES file as a STEP file in millimetres, each a
/// `MANIFOLD_SOLID_BREP` or, with hollows, a `BREP_WITH_VOIDS`, its faces named
/// by their IGES entities. A file without a solid refuses. Nothing is checked
/// or moved here; opening the result does that.
pub fn iges_solids_as_step(bytes: &[u8]) -> Result<Vec<u8>, ImportRefusal> {
    let (file, resolution) = file_and_resolution(bytes)?;
    if file.solids.is_empty() {
        return Err(unsupported("an IGES file without a solid"));
    }
    let mut out = Writer {
        text: StepText::new("solids of an IGES file"),
        vertices: BTreeMap::new(),
        edges: BTreeMap::new(),
    };
    let solids = file
        .solids
        .iter()
        .map(|solid| out.solid(solid))
        .collect::<Result<Vec<_>, _>>()?;
    Ok(out.text.finish_with_accuracy(&solids, resolution.as_ref()))
}

/// Every body of an IGES file, solids and surface models, as a STEP file in
/// millimetres. A solid is a `MANIFOLD_SOLID_BREP` or `BREP_WITH_VOIDS` and a
/// surface model a `SHELL_BASED_SURFACE_MODEL`; their faces keep their IGES
/// names. The file's global resolution, when it states one, is the uncertainty
/// the STEP file states. Nothing is checked or moved here; opening the result
/// does that.
pub fn iges_bodies_as_step(bytes: &[u8]) -> Result<Vec<u8>, ImportRefusal> {
    let (file, resolution) = file_and_resolution(bytes)?;
    if file.solids.is_empty() && file.surface_models.is_empty() {
        return Err(unsupported("an IGES file without a body"));
    }
    let mut out = Writer {
        text: StepText::new("bodies of an IGES file"),
        vertices: BTreeMap::new(),
        edges: BTreeMap::new(),
    };
    let solids = file
        .solids
        .iter()
        .map(|solid| out.solid(solid))
        .collect::<Result<Vec<_>, _>>()?;
    let surfaces = file
        .surface_models
        .iter()
        .map(|surface| out.surface_model(surface))
        .collect::<Result<Vec<_>, _>>()?;
    let bodies: Vec<u32> = solids.into_iter().chain(surfaces).collect();
    Ok(out.text.finish_with_accuracy(&bodies, resolution.as_ref()))
}

/// Reads the file strictly, and keeps the stated resolution to put in the STEP
/// file's own context.
fn file_and_resolution(bytes: &[u8]) -> Result<(crate::StepFile, Option<Rational>), ImportRefusal> {
    let parsed = crate::iges::parse(bytes)?;
    let resolution = parsed.resolution.clone();
    let dec = Decider::default();
    let file = parsed.reader(&dec, &crate::iges::Strict).file()?;
    Ok((file, resolution))
}

fn unsupported(what: &str) -> ImportRefusal {
    ImportRefusal::Unsupported {
        entity: "file".into(),
        type_name: what.into(),
        refusal: None,
    }
}

/// A STEP real, which has a point.
fn number(x: &Rational) -> String {
    let mut s = x
        .to_decimal_exact()
        .unwrap_or_else(|| format!("{}", x.to_f64_nearest()));
    if !s.contains('.') {
        s.push('.');
    }
    s
}

fn numbers(values: &[Rational]) -> String {
    let values: Vec<String> = values.iter().map(number).collect();
    format!("({})", values.join(","))
}

/// Distinct knots and their multiplicities.
fn knots(all: &[Rational]) -> [String; 2] {
    let mut distinct: Vec<(&Rational, usize)> = Vec::new();
    for knot in all {
        match distinct.last_mut() {
            Some((last, count)) if *last == knot => *count += 1,
            _ => distinct.push((knot, 1)),
        }
    }
    let counts: Vec<String> = distinct.iter().map(|k| k.1.to_string()).collect();
    let knots: Vec<String> = distinct.iter().map(|k| number(k.0)).collect();
    [counts, knots].map(|row| format!("({})", row.join(",")))
}

fn logical(x: bool) -> &'static str {
    if x { ".T." } else { ".F." }
}

struct Writer {
    text: StepText,
    /// The written vertices and edges, by the names the reader gave them.
    vertices: BTreeMap<String, u32>,
    edges: BTreeMap<String, u32>,
}

impl Writer {
    fn point(&mut self, p: &Vec3) -> u32 {
        self.text
            .add(&format!("CARTESIAN_POINT('',{})", numbers(p)))
    }

    fn direction(&mut self, d: &Vec3) -> u32 {
        self.text.add(&format!("DIRECTION('',{})", numbers(d)))
    }

    fn placement(&mut self, p: &Placement) -> u32 {
        let (o, z, x) = (
            self.point(&p.origin),
            self.direction(&p.axis),
            self.direction(&p.ref_dir),
        );
        self.text
            .add(&format!("AXIS2_PLACEMENT_3D('',#{o},#{z},#{x})"))
    }

    /// An entity of a placement and the numbers after it.
    fn placed(&mut self, name: &str, p: &Placement, rest: &[String]) -> u32 {
        let p = self.placement(p);
        let mut body = format!("{name}('',#{p}");
        for value in rest {
            write!(body, ",{value}").expect("writing to a string");
        }
        body.push(')');
        self.text.add(&body)
    }

    fn surface(&mut self, surface: &Surface) -> Result<u32, ImportRefusal> {
        Ok(match surface {
            Surface::Plane(p) => self.placed("PLANE", p, &[]),
            Surface::Cylinder(p, r) => self.placed("CYLINDRICAL_SURFACE", p, &[number(r)]),
            Surface::Cone45(p, r) => {
                let angle = StepText::number(std::f64::consts::FRAC_PI_4);
                self.placed("CONICAL_SURFACE", p, &[number(r), angle])
            }
            Surface::Cone(p, r, angle) => {
                let mut radians = angle.value.to_f64_nearest();
                if angle.degrees {
                    radians = radians.to_radians();
                }
                let angle = StepText::number(radians);
                self.placed("CONICAL_SURFACE", p, &[number(r), angle])
            }
            Surface::Sphere(p, r) => self.placed("SPHERICAL_SURFACE", p, &[number(r)]),
            Surface::Torus(p, major, minor) => {
                self.placed("TOROIDAL_SURFACE", p, &[number(major), number(minor)])
            }
            Surface::TorusSheet(p, major, minor) => self.placed(
                "DEGENERATE_TOROIDAL_SURFACE",
                p,
                &[number(major), number(minor), ".T.".into()],
            ),
            Surface::BSpline(s) => {
                let g = &s.geometry;
                let [nu, nv] = g.control_count();
                let [du, dv] = g.degrees();
                let net: Vec<String> = (0..nu)
                    .map(|u| {
                        let row: Vec<u32> = (0..nv)
                            .map(|v| self.point(&g.controls()[u * nv + v]))
                            .collect();
                        list(&row)
                    })
                    .collect();
                let net = net.join(",");
                let weights: Vec<String> = g.weights().chunks(nv).map(numbers).collect();
                let [ku, kv] = g.knots();
                let [[cu, ku], [cv, kv]] = [knots(ku), knots(kv)];
                self.text.add(&format!(
                    "(BOUNDED_SURFACE() B_SPLINE_SURFACE({du},{dv},({net}),.UNSPECIFIED.,.F.,.F.,.F.) \
                     B_SPLINE_SURFACE_WITH_KNOTS({cu},{cv},{ku},{kv},.UNSPECIFIED.) \
                     GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_SURFACE(({})) \
                     REPRESENTATION_ITEM('') SURFACE())",
                    weights.join(",")
                ))
            }
            Surface::Retained(_) => return Err(unsupported("a surface kept unread")),
        })
    }

    fn curve(&mut self, curve: &Curve) -> Result<u32, ImportRefusal> {
        Ok(match curve {
            Curve::Line(origin, along) => {
                let (o, d) = (self.point(origin), self.direction(along));
                let v = self.text.add(&format!("VECTOR('',#{d},1.)"));
                self.text.add(&format!("LINE('',#{o},#{v})"))
            }
            Curve::Circle(p, r) => self.placed("CIRCLE", p, &[number(r)]),
            Curve::Ellipse(p, a, b) => self.placed("ELLIPSE", p, &[number(a), number(b)]),
            Curve::Hyperbola(p, a, b) => self.placed("HYPERBOLA", p, &[number(a), number(b)]),
            Curve::BSpline(s) => {
                let g = &s.geometry;
                let degree = g.degree();
                let poles: Vec<u32> = g.controls().iter().map(|p| self.point(p)).collect();
                let poles = list(&poles);
                let [counts, knots] = knots(g.knots());
                self.text.add(&format!(
                    "(BOUNDED_CURVE() B_SPLINE_CURVE({degree},{poles},.UNSPECIFIED.,.F.,.F.) \
                     B_SPLINE_CURVE_WITH_KNOTS({counts},{knots},.UNSPECIFIED.) CURVE() \
                     GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_CURVE({}) \
                     REPRESENTATION_ITEM(''))",
                    numbers(g.weights())
                ))
            }
            Curve::Retained(_) => return Err(unsupported("a curve kept unread")),
        })
    }

    fn vertex(&mut self, vertex: &Vertex) -> u32 {
        if let Some(&id) = self.vertices.get(&vertex.name) {
            return id;
        }
        let p = self.point(&vertex.point);
        let id = self.text.add(&format!("VERTEX_POINT('',#{p})"));
        self.vertices.insert(vertex.name.clone(), id);
        id
    }

    fn face(&mut self, face: &Face) -> Result<u32, ImportRefusal> {
        let mut bounds = Vec::with_capacity(face.loops.len());
        for boundary in &face.loops {
            let lp = match &boundary.vertex {
                Some(vertex) => {
                    let v = self.vertex(vertex);
                    self.text.add(&format!("VERTEX_LOOP('',#{v})"))
                }
                None => {
                    let mut uses = Vec::with_capacity(boundary.edges.len());
                    for used in &boundary.edges {
                        let edge = match self.edges.get(&used.edge) {
                            Some(&id) => id,
                            None => {
                                let (a, b) = (self.vertex(&used.start), self.vertex(&used.end));
                                let curve = self.curve(&used.curve)?;
                                let along = logical(used.curve_same_sense);
                                let id = self
                                    .text
                                    .add(&format!("EDGE_CURVE('',#{a},#{b},#{curve},{along})"));
                                self.edges.insert(used.edge.clone(), id);
                                id
                            }
                        };
                        let forward = logical(used.forward);
                        uses.push(
                            self.text
                                .add(&format!("ORIENTED_EDGE('',*,*,#{edge},{forward})")),
                        );
                    }
                    self.text.add(&format!("EDGE_LOOP('',{})", list(&uses)))
                }
            };
            let kind = if boundary.outer {
                "FACE_OUTER_BOUND"
            } else {
                "FACE_BOUND"
            };
            let turn = logical(boundary.orientation);
            bounds.push(self.text.add(&format!("{kind}('',#{lp},{turn})")));
        }
        let surface = self.surface(&face.surface)?;
        Ok(self
            .text
            .face(&face.name, &bounds, surface, face.same_sense))
    }

    fn solid(&mut self, solid: &Solid) -> Result<u32, ImportRefusal> {
        let mut shells = Vec::new();
        for shell in solid.shells() {
            shells.push(
                shell
                    .iter()
                    .map(|face| self.face(face))
                    .collect::<Result<Vec<_>, _>>()?,
            );
        }
        Ok(self.text.solid(&solid.name, &shells[0], &shells[1..]))
    }

    fn surface_model(&mut self, model: &SurfaceModel) -> Result<u32, ImportRefusal> {
        let mut shells = Vec::with_capacity(model.shells.len());
        for shell in &model.shells {
            let faces = shell
                .faces
                .iter()
                .map(|face| self.face(face))
                .collect::<Result<Vec<_>, _>>()?;
            shells.push((shell.closed, faces));
        }
        Ok(self.text.surface_model(&model.name, &shells))
    }
}
