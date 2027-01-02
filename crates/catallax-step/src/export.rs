use catallax_shapes::RationalBox;
use std::collections::BTreeMap;
use std::rc::Rc;

use catallax_intersect::{CurveForm, curve_form};
use catallax_numbers::{
    Answer, Answered, BoundKind, Decider, Mark, Outcome, Rational, Real, Refusal, StrictSign,
};
use catallax_shapes::{CurveId, Point3, Surface, SurfaceId, Torus, TorusSheet, Vector3};
use catallax_topology::{
    BodyId, BodyKind, EdgeId, FaceId, FaceStyle, Loop, Model, Sense, ShellId, VertexId,
};

use crate::document::{BREP, MILLI, PROVEN, PartDocument, PartReferences, Preamble};
use crate::graph::{Graph, Id, boolean, refs, string, text};
use crate::number::{self, Number, Point};
use crate::{StepOptions, StepReport};

#[path = "export/charts.rs"]
mod charts;
#[path = "export/conic_arc.rs"]
mod conic_arc;
#[path = "export/envelope.rs"]
mod envelope;
#[path = "export/linear_fillet.rs"]
mod linear_fillet;
#[path = "export/mitre.rs"]
mod mitre;
#[path = "export/pipe.rs"]
mod pipe;
#[path = "export/pipe_end.rs"]
mod pipe_end;
#[path = "export/rational_patch.rs"]
mod rational_patch;
#[path = "export/saddle.rs"]
mod saddle;
#[path = "export/spline_fillet.rs"]
mod spline_fillet;
#[path = "export/spline_wall.rs"]
mod spline_wall;

struct Vertex {
    id: Id,
    point: Point,
}

struct Edge {
    id: Id,
    /// The second half of an edge written as two, from start to end.
    rest: Option<Id>,
    bounds: RationalBox,
}

#[derive(Default)]
struct Topology {
    vertices: BTreeMap<VertexId, Rc<Vertex>>,
    edges: BTreeMap<EdgeId, Rc<Edge>>,
    ring_vertices: BTreeMap<EdgeId, Rc<Vertex>>,
    chart: Option<charts::ChartTopology>,
}

struct Curve {
    id: Id,
    error: Rational,
    line_origin: Option<[Rational; 3]>,
    bounds: Option<RationalBox>,
    // Semi-axis ratio bounds the inverse parameter map of an ellipse.
    aspect: Rational,
    diameter: Rational,
    /// The conic this is, with every number exact.
    conic: Option<Rc<CurveForm>>,
}

struct CurveProduct {
    curve: Curve,
    written: Option<crate::pcurve::Curve>,
}

struct Placement {
    id: Id,
    origin: Point,
    error: Rational,
    written: Option<std::sync::Arc<crate::pcurve::Placement>>,
}

struct SurfaceGeometry {
    id: Id,
    origin: RationalBox,
    base_error: Rational,
    extent_error: Rational,
}

pub(crate) struct Exporter<'a> {
    model: &'a Model,
    options: &'a StepOptions,
    dec: &'a mut Decider,
    graph: Graph,
    curves: BTreeMap<CurveId, Option<Rc<Curve>>>,
    surfaces: BTreeMap<SurfaceId, SurfaceGeometry>,
    report: StepReport,
    face_regions: bool,
    face_errors: BTreeMap<FaceId, Rational>,
    edge_errors: BTreeMap<EdgeId, Rational>,
    bands: crate::band::Plan,
    band_period: Option<Rc<Number>>,
    chart_state: Option<charts::State>,
    fillet: bool,
    envelopes: BTreeMap<SurfaceId, Rc<envelope::Written>>,
    pipe_rails: BTreeMap<EdgeId, (FaceId, usize)>,
    pipe_rotations: BTreeMap<SurfaceId, bool>,
    approximate_pipe_ends: bool,
    saddle_rails: BTreeMap<EdgeId, (FaceId, usize)>,
    linear_rows: BTreeMap<EdgeId, linear_fillet::Row>,
    linear_faces: BTreeMap<FaceId, [Option<EdgeId>; 4]>,
    mitre_rows: BTreeMap<EdgeId, mitre::Row>,
    mitre_faces: BTreeMap<FaceId, [EdgeId; 3]>,
    rational_rows: BTreeMap<EdgeId, rational_patch::Rows>,
    rational_faces: BTreeMap<FaceId, [rational_patch::Row; 4]>,
    /// Multi-chart atlas surfaces whose faces all run along chart rows, so
    /// that the piecewise carrier gives each edge an exact pcurve.
    row_atlases: std::collections::BTreeSet<SurfaceId>,
    fillet_edges: BTreeMap<EdgeId, spline_fillet::Plan>,
    trimmed_faces: std::collections::BTreeSet<FaceId>,
    /// The complete patch's refusal of the first cut face, which the general
    /// writer takes.
    cut_refusal: Rc<std::cell::OnceCell<Refusal>>,
    /// The extruded spline walls each edge bounds, and what is written of them.
    wall_edges: BTreeMap<EdgeId, Vec<SurfaceId>>,
    walls: BTreeMap<SurfaceId, Rc<spline_wall::Wall>>,
    wall_points: BTreeMap<[String; 3], Id>,
    wall_parameters: BTreeMap<(SurfaceId, VertexId), Number>,
    wall_context: Option<Id>,
    /// The written `ADVANCED_FACE` entities of each model face.
    written_faces: BTreeMap<FaceId, Vec<Id>>,
    /// The axis and reference direction to write a ball with in place of its own.
    balls: BTreeMap<SurfaceId, [Vector3; 2]>,
    pmi: Option<crate::pmi::Pmi<FaceId>>,
    /// Face colours and layers to write with the faces.
    styles: BTreeMap<FaceId, FaceStyle>,
}

impl<'a> Exporter<'a> {
    pub(crate) fn new(model: &'a Model, options: &'a StepOptions, dec: &'a mut Decider) -> Self {
        Self {
            model,
            options,
            dec,
            graph: Graph::default(),
            curves: BTreeMap::new(),
            surfaces: BTreeMap::new(),
            report: StepReport::default(),
            face_regions: false,
            face_errors: BTreeMap::new(),
            edge_errors: BTreeMap::new(),
            bands: crate::band::Plan::default(),
            band_period: None,
            chart_state: None,
            fillet: false,
            envelopes: BTreeMap::new(),
            pipe_rails: BTreeMap::new(),
            pipe_rotations: BTreeMap::new(),
            approximate_pipe_ends: false,
            saddle_rails: BTreeMap::new(),
            linear_rows: BTreeMap::new(),
            linear_faces: BTreeMap::new(),
            mitre_rows: BTreeMap::new(),
            mitre_faces: BTreeMap::new(),
            rational_rows: BTreeMap::new(),
            rational_faces: BTreeMap::new(),
            row_atlases: std::collections::BTreeSet::new(),
            fillet_edges: BTreeMap::new(),
            trimmed_faces: std::collections::BTreeSet::new(),
            cut_refusal: Rc::default(),
            wall_edges: BTreeMap::new(),
            walls: BTreeMap::new(),
            wall_points: BTreeMap::new(),
            wall_parameters: BTreeMap::new(),
            wall_context: None,
            written_faces: BTreeMap::new(),
            balls: BTreeMap::new(),
            pmi: None,
            styles: BTreeMap::new(),
        }
    }

    /// Writes these face colours and layers with the faces.
    pub(crate) fn styles(mut self, styles: BTreeMap<FaceId, FaceStyle>) -> Self {
        self.styles = styles;
        self
    }

    /// Styles each written face: one `STYLED_ITEM` per face entity under one
    /// presentation representation, and one `PRESENTATION_LAYER_ASSIGNMENT`
    /// per layer. A face this file does not hold has nothing to style.
    fn face_styles(&mut self, context: Id) -> Result<Vec<Id>, Refusal> {
        let mut by_colour: BTreeMap<[Rational; 3], Vec<Id>> = BTreeMap::new();
        let mut by_layer: BTreeMap<String, Vec<Id>> = BTreeMap::new();
        for (face, style) in &self.styles {
            let Some(ids) = self.written_faces.get(face) else {
                continue;
            };
            if let Some(colour) = &style.colour {
                by_colour.entry(colour.clone()).or_default().extend(ids);
            }
            if let Some(layer) = &style.layer {
                by_layer.entry(layer.clone()).or_default().extend(ids);
            }
        }
        let mut roots = Vec::new();
        let mut styled = Vec::new();
        for (colour, faces) in by_colour {
            if colour
                .iter()
                .any(|value| value < &Rational::zero() || value > &Rational::one())
            {
                return Err(Refusal::new(
                    "step.style-invalid",
                    "RGB channels must be between zero and one",
                ));
            }
            let [r, g, b] = colour.each_ref().map(|c| number::rational(c, 17).text);
            let rgb = self
                .graph
                .add("COLOUR_RGB", vec![text("''"), text(r), text(g), text(b)]);
            let paint = self
                .graph
                .add("FILL_AREA_STYLE_COLOUR", vec![text("''"), rgb.into()]);
            let fill = self
                .graph
                .add("FILL_AREA_STYLE", vec![text("''"), refs([paint])]);
            let area = self.graph.add("SURFACE_STYLE_FILL_AREA", vec![fill.into()]);
            let side = self
                .graph
                .add("SURFACE_SIDE_STYLE", vec![text("''"), refs([area])]);
            let usage = self
                .graph
                .add("SURFACE_STYLE_USAGE", vec![text(".BOTH."), side.into()]);
            let assignment = self
                .graph
                .add("PRESENTATION_STYLE_ASSIGNMENT", vec![refs([usage])]);
            for face in faces {
                styled.push(self.graph.add(
                    "STYLED_ITEM",
                    vec![text("''"), refs([assignment]), face.into()],
                ));
            }
        }
        if !styled.is_empty() {
            roots.push(self.graph.add(
                "MECHANICAL_DESIGN_GEOMETRIC_PRESENTATION_REPRESENTATION",
                vec![text("''"), refs(styled), context.into()],
            ));
        }
        for (layer, faces) in by_layer {
            roots.push(self.graph.add(
                "PRESENTATION_LAYER_ASSIGNMENT",
                vec![text(string(&layer)), text("''"), refs(faces)],
            ));
        }
        Ok(roots)
    }

    /// Writes this manufacturing information with the body.
    pub(crate) fn pmi(mut self, pmi: Option<crate::pmi::Pmi<FaceId>>) -> Self {
        self.pmi = pmi;
        self
    }
    pub(crate) fn face_regions(mut self, enabled: bool) -> Self {
        self.face_regions = enabled;
        self
    }

    fn face_name(&mut self, face: FaceId) -> crate::graph::Field {
        if !self.face_regions {
            return text("''");
        }
        let file_region = format!("face-{}-{}", face.index(), self.report.face_map.len());
        let file_domain = match self.model.geom().surface(self.model.face(face).surface) {
            Surface::BSpline(catallax_shapes::SplineSupport::RationalPatch(patch)) => {
                Some(patch.domain().clone())
            }
            _ => None,
        };
        let field = text(format!("'{file_region}'"));
        self.report.face_map.push(crate::StepFaceRegion {
            face,
            file_region,
            file_domain,
        });
        field
    }

    fn fillet_scope(mut self, fillet: bool) -> Self {
        self.fillet |= fillet;
        self
    }

    pub(crate) fn regularizations(
        mut self,
        records: Vec<crate::StepRegularization>,
        face_errors: BTreeMap<FaceId, Rational>,
        edge_errors: BTreeMap<EdgeId, Rational>,
    ) -> Self {
        self.report.regularizations = records;
        self.face_errors = face_errors;
        self.edge_errors = edge_errors;
        self
    }

    pub(crate) fn charts(mut self, plan: crate::chart::Plan) -> Self {
        self.report.added_edges += plan.added_edges;
        self.report.added_vertices += plan.added_vertices;
        let fillet = self.fillet
            || plan
                .faces
                .keys()
                .any(|&face| crate::trim::fillet_face(self.model, face));
        self.chart_state = Some(charts::State::new(plan, fillet));
        self
    }

    fn digits(&self) -> u32 {
        self.options.significant_digits.max(1)
    }

    fn deviation(&mut self, error: Rational) {
        self.report.max_deviation = self.report.max_deviation.clone().max(error);
    }

    fn point_entity(&mut self, point: &Point) -> Id {
        self.graph.add(
            "CARTESIAN_POINT",
            vec![
                text("''"),
                text(format!(
                    "({},{},{})",
                    point.xyz[0].text, point.xyz[1].text, point.xyz[2].text
                )),
            ],
        )
    }

    fn direction_entity(&mut self, point: &Point) -> Id {
        self.graph.add(
            "DIRECTION",
            vec![
                text("''"),
                text(format!(
                    "({},{},{})",
                    point.xyz[0].text, point.xyz[1].text, point.xyz[2].text
                )),
            ],
        )
    }

    fn placement(
        &mut self,
        origin: &Point3,
        axis: &Vector3,
        reference: &Vector3,
        capture: bool,
    ) -> Result<Placement, Refusal> {
        let p = number::point(origin, self.digits(), self.dec)?;
        let z = number::direction(axis, self.digits(), self.dec)?;
        let x = number::direction(reference, self.digits(), self.dec)?;
        let error = number::frame_error(&x, &z);
        let written = if capture {
            Some(std::sync::Arc::new(crate::pcurve::Placement::new(
                p.xyz.each_ref().map(|n| n.value.clone()),
                z.xyz.each_ref().map(|n| n.value.clone()),
                x.xyz.each_ref().map(|n| n.value.clone()),
            )?))
        } else {
            None
        };
        let location = self.point_entity(&p);
        let axis = self.direction_entity(&z);
        let reference = self.direction_entity(&x);
        let id = self.graph.add(
            "AXIS2_PLACEMENT_3D",
            vec![text("''"), location.into(), axis.into(), reference.into()],
        );
        Ok(Placement {
            id,
            origin: p,
            error,
            written,
        })
    }

    fn vertex_point(&mut self, point: Point) -> Rc<Vertex> {
        self.deviation(point.error());
        let p = self.point_entity(&point);
        let id = self.graph.add("VERTEX_POINT", vec![text("''"), p.into()]);
        self.report.vertices += 1;
        Rc::new(Vertex { id, point })
    }

    fn added_vertex(&mut self, point: &Point3) -> Result<Rc<Vertex>, Refusal> {
        let point = number::point(point, self.digits(), self.dec)?;
        self.report.added_vertices += 1;
        Ok(self.vertex_point(point))
    }

    fn vertex(&mut self, id: VertexId, topology: &mut Topology) -> Result<Rc<Vertex>, Refusal> {
        if let Some(vertex) = topology.vertices.get(&id) {
            return Ok(vertex.clone());
        }
        let point = match self
            .chart_state
            .as_mut()
            .and_then(|state| state.plan.written_vertices.remove(&id))
        {
            Some(point) => point,
            None => number::vertex(self.model, id, self.options, self.dec)?,
        };
        let vertex = self.vertex_point(point);
        topology.vertices.insert(id, vertex.clone());
        Ok(vertex)
    }

    fn analytic_curve(&mut self, id: CurveId) -> Result<Option<Rc<Curve>>, Refusal> {
        if let Some(curve) = self.curves.get(&id) {
            return Ok(curve.clone());
        }
        let mut form = if let Some(form) = self.bands.curves.get(&id) {
            form.clone()
        } else {
            curve_form(self.model.geom(), id, self.dec)?
        };
        if self.pipe_rails.iter().any(|(edge, (face, _))| {
            self.model.edge(*edge).curve == id
                && self.pipe_rotations.get(&self.model.face(*face).surface) == Some(&true)
        }) && let CurveForm::Ellipse { major_dir, .. } = &mut form
        {
            *major_dir = major_dir.scaled(&Real::from_i64(-1));
        }
        let capture = self
            .chart_state
            .as_ref()
            .is_some_and(|state| state.plan.curves.contains(&id));
        let curve = match self.curve_geometry(&form, capture)? {
            Some(mut product) => {
                if !matches!(form, CurveForm::Line { .. }) {
                    product.curve.conic = Some(Rc::new(form.clone()));
                }
                if let Some(written) = product.written {
                    self.chart_state
                        .as_mut()
                        .expect("captured chart geometry")
                        .analytic
                        .insert(
                            id,
                            Rc::new(charts::Analytic {
                                written,
                                exact: form,
                            }),
                        );
                }
                Some(Rc::new(product.curve))
            }
            None => None,
        };
        self.curves.insert(id, curve.clone());
        Ok(curve)
    }

    fn curve_geometry(
        &mut self,
        form: &CurveForm,
        capture: bool,
    ) -> Result<Option<CurveProduct>, Refusal> {
        let curve = match form {
            CurveForm::Line { origin, dir } => {
                let p = number::point(origin, self.digits(), self.dec)?;
                let d = number::direction(dir, self.digits(), self.dec)?;
                let location = self.point_entity(&p);
                let direction = self.direction_entity(&d);
                let vector = self
                    .graph
                    .add("VECTOR", vec![text("''"), direction.into(), text("1.")]);
                let id = self
                    .graph
                    .add("LINE", vec![text("''"), location.into(), vector.into()]);
                let written = capture.then(|| crate::pcurve::Curve::Line {
                    origin: p.xyz.each_ref().map(|n| n.value.clone()),
                    direction: d.xyz.each_ref().map(|n| n.value.clone()),
                });
                CurveProduct {
                    curve: Curve {
                        id,
                        error: p.error(),
                        line_origin: Some(p.xyz.map(|n| n.value)),
                        bounds: None,
                        aspect: d.error() * Rational::from_i64(2),
                        diameter: Rational::zero(),
                        conic: None,
                    },
                    written,
                }
            }
            CurveForm::Circle {
                center,
                normal,
                radius_sq,
                ref_dir,
            } => {
                let radius = number::real(&number::sqrt_real(radius_sq), self.digits(), self.dec)?;
                self.ellipse(center, normal, ref_dir, radius, None, capture)?
            }
            CurveForm::Ellipse {
                center,
                normal,
                major_dir,
                major_sq,
                minor_sq,
            } => {
                let major = number::real(&number::sqrt_real(major_sq), self.digits(), self.dec)?;
                let minor = number::real(&number::sqrt_real(minor_sq), self.digits(), self.dec)?;
                self.ellipse(center, normal, major_dir, major, Some(minor), capture)?
            }
            CurveForm::Parabola {
                vertex,
                normal,
                axis_dir,
                focal,
            } => {
                let focal = number::real(focal, self.digits(), self.dec)?;
                let value = focal.value.clone();
                let (curve, placement) =
                    self.open_conic("PARABOLA", vertex, normal, axis_dir, vec![focal], capture)?;
                CurveProduct {
                    curve,
                    written: placement.map(|placement| crate::pcurve::Curve::Parabola {
                        placement,
                        focal: value,
                    }),
                }
            }
            CurveForm::Hyperbola {
                center,
                normal,
                axis_dir,
                transverse_sq,
                conjugate_sq,
                branch,
            } => {
                let major =
                    number::real(&number::sqrt_real(transverse_sq), self.digits(), self.dec)?;
                let minor =
                    number::real(&number::sqrt_real(conjugate_sq), self.digits(), self.dec)?;
                let values = [major.value.clone(), minor.value.clone()];
                // The negative branch is the positive one of the reversed frame.
                let (normal, axis_dir) = if *branch == catallax_numbers::StrictSign::Negative {
                    (
                        normal.scaled(&Real::from_i64(-1)),
                        axis_dir.scaled(&Real::from_i64(-1)),
                    )
                } else {
                    (normal.clone(), axis_dir.clone())
                };
                let (curve, placement) = self.open_conic(
                    "HYPERBOLA",
                    center,
                    &normal,
                    &axis_dir,
                    vec![major, minor],
                    capture,
                )?;
                let [major, minor] = values;
                CurveProduct {
                    curve,
                    written: placement.map(|placement| crate::pcurve::Curve::Hyperbola {
                        placement,
                        major,
                        minor,
                    }),
                }
            }
            // Native splines and retained sections use the finite-arc proof
            // route of general branches. The common fitter must certify
            // the Taylor remainder, rounding and endpoint replacement.
            CurveForm::BSpline(_) | CurveForm::PatchSection(_) | CurveForm::Branch => {
                return Ok(None);
            }
            _ => return Err(unsupported()),
        };
        Ok(Some(curve))
    }

    fn open_conic(
        &mut self,
        name: &'static str,
        center: &Point3,
        normal: &Vector3,
        reference: &Vector3,
        dimensions: Vec<Number>,
        capture: bool,
    ) -> Result<(Curve, Option<std::sync::Arc<crate::pcurve::Placement>>), Refusal> {
        let placement = self.placement(center, normal, reference, capture)?;
        let mut aspect = placement.error;
        let mut fields = vec![text("''"), placement.id.into()];
        for dimension in dimensions {
            let lower = &dimension.value - &dimension.error;
            if lower <= Rational::zero() {
                return Err(number::budget(
                    "rounded conic dimension has no positive lower bound",
                ));
            }
            aspect = aspect + &dimension.error / &lower;
            fields.push(text(dimension.text));
        }
        let error = placement.origin.error() * (Rational::one() + aspect.clone());
        let curve = Curve {
            id: self.graph.add(name, fields),
            error,
            line_origin: Some(placement.origin.xyz.map(|n| n.value)),
            bounds: None,
            aspect,
            diameter: Rational::zero(),
            conic: None,
        };
        Ok((curve, placement.written))
    }

    fn ellipse(
        &mut self,
        center: &Point3,
        axis: &Vector3,
        reference: &Vector3,
        major: Number,
        minor: Option<Number>,
        capture: bool,
    ) -> Result<CurveProduct, Refusal> {
        if major.value <= Rational::zero() {
            return Err(number::budget("rounded radius is not positive"));
        }
        let placement = self.placement(center, axis, reference, capture)?;
        let written = placement
            .written
            .map(|placement| crate::pcurve::Curve::Ellipse {
                placement,
                major: major.value.clone(),
                minor: minor
                    .as_ref()
                    .map_or_else(|| major.value.clone(), |n| n.value.clone()),
            });
        let radius_upper = &major.value.abs() + &major.error;
        let mut error =
            placement.origin.error() + &radius_upper * &placement.error + major.error.clone();
        let mut fields = vec![text("''"), placement.id.into(), text(major.text.clone())];
        let (name, aspect) = if let Some(minor) = minor {
            if minor.value <= Rational::zero() || major.value < minor.value {
                return Err(number::budget(
                    "rounded ellipse axes are not ordered and positive",
                ));
            }
            let aspect = &radius_upper / &minor.value;
            error = &error + &minor.error;
            fields.push(text(minor.text));
            ("ELLIPSE", aspect)
        } else {
            ("CIRCLE", &radius_upper / &major.value)
        };
        let id = self.graph.add(name, fields);
        let bounds = std::array::from_fn(|i| {
            let n = &placement.origin.xyz[i];
            [
                &(&n.value - &n.error) - &radius_upper,
                &(&n.value + &n.error) + &radius_upper,
            ]
        });
        Ok(CurveProduct {
            curve: Curve {
                id,
                error,
                line_origin: None,
                bounds: Some(bounds),
                aspect,
                diameter: radius_upper * Rational::from_i64(2),
                conic: None,
            },
            written,
        })
    }

    fn edge_entity(&mut self, start: Id, end: Id, curve: Id, same: bool) -> Id {
        self.report.edges += 1;
        self.graph.add(
            "EDGE_CURVE",
            vec![
                text("''"),
                start.into(),
                end.into(),
                curve.into(),
                boolean(same),
            ],
        )
    }

    fn edge(&mut self, id: EdgeId, topology: &mut Topology) -> Result<Rc<Edge>, Refusal> {
        if let Some(edge) = topology.edges.get(&id) {
            return Ok(edge.clone());
        }
        if self.fillet_edges.contains_key(&id) {
            return self.fillet_edge(id, topology);
        }
        if self.rational_rows.contains_key(&id) {
            return self.rational_edge(id, topology);
        }
        if let Some(plan) = self.bands.envelope_edges.get(&id).cloned() {
            return self.envelope_edge(id, &plan, topology);
        }
        if self.saddle_rails.contains_key(&id) {
            return self.saddle_edge(id, topology);
        }
        if self.conical_rail_of(id) {
            return self.conical_rail(id, topology);
        }
        if self.linear_rows.contains_key(&id) {
            return self.linear_edge(id, topology);
        }
        if self.mitre_rows.contains_key(&id) {
            return self.mitre_edge(id, topology);
        }
        if let Some(edge) = self.wall_edge(id, topology)? {
            return Ok(edge);
        }
        let source = self.model.edge(id).clone();
        let (start, end) = match (source.start, source.end) {
            (Some(a), Some(b)) => (self.vertex(a, topology)?, self.vertex(b, topology)?),
            (None, None) => {
                if !catallax_intersect::curve_is_closed(self.model.geom(), source.curve, self.dec)?
                {
                    return Err(unsupported());
                }
                let origin = self.bands.rings.get(&id).map_or_else(
                    || {
                        self.model
                            .geom()
                            .curve(source.curve)
                            .parameter_origin(self.model.geom())
                    },
                    |ring| ring.origin.clone(),
                );
                let v = self.added_vertex(&origin)?;
                topology.ring_vertices.insert(id, v.clone());
                (v.clone(), v)
            }
            _ => panic!("edge has only one endpoint"),
        };
        let capture = self.has_chart_edge(id, topology);
        let mut geometry = None;
        let mut end_pcurve = None;
        let mut generators = Vec::new();
        let (curve, bounds, same, error) = if let Some(curve) = self.analytic_curve(source.curve)? {
            if curve.line_origin.is_some() {
                check_written_line(&start.point, &end.point)?;
            }
            let part = self.conic_part(id, &curve, [&start.point, &end.point], capture)?;
            if part.is_none()
                && let Some(edge) = self.corner_edge(id, &curve, [&start, &end], capture)?
            {
                topology.edges.insert(id, edge.clone());
                return Ok(edge);
            }
            if part.is_none() && capture {
                let captured = self
                    .chart_state
                    .as_ref()
                    .expect("chart edge")
                    .analytic
                    .get(&source.curve)
                    .ok_or_else(unsupported)?
                    .clone();
                geometry = Some(charts::Geometry::Analytic(captured));
            }
            let (written, bounds, error) = if let Some(part) = part {
                geometry = part.geometry;
                (part.id, part.bounds, part.error)
            } else if let Some(bounds) = &curve.bounds {
                let error = arc_error(&curve, &start, &end);
                (curve.id, bounds.clone(), error)
            } else {
                let origin = curve.line_origin.as_ref().expect("line origin");
                let extent = start.point.extent(origin).max(end.point.extent(origin));
                generators = self.wall_generators(id, &curve, &extent)?;
                let error = (&curve.error + &(&extent * &curve.aspect)) * Rational::from_i64(2)
                    + start.point.error().max(end.point.error());
                (curve.id, endpoint_bounds(&start.point, &end.point), error)
            };
            (
                written,
                bounds,
                source.sense == Sense::Same,
                error + self.edge_errors.get(&id).cloned().unwrap_or_default(),
            )
        } else {
            let pipe_section = matches!(
                self.model.geom().curve(source.curve),
                catallax_shapes::Curve::PatchSection(_)
            ) && self
                .model
                .coedges_of_edge(id)
                .into_iter()
                .filter_map(|coedge| self.model.owner_of_coedge(coedge))
                .any(|(_, face)| self.rolling_pipe(face).is_some());
            let order = if pipe_section { 3 } else { crate::fit::DEGREE };
            let from = source.start.map(|v| self.model.vertex(v).point);
            let to = source.end.map(|v| self.model.vertex(v).point);
            let (from, to) = if source.sense == Sense::Same {
                (from, to)
            } else {
                (to, from)
            };
            // A corner of a body with tolerances may lie off its curve by its own, or by
            // the edge's.
            let corners = [source.start, source.end].into_iter().flatten();
            let corners = corners.filter_map(|v| self.model.vertex(v).tolerance.as_ref());
            let within = corners
                .chain(source.tolerance.as_ref())
                .map(|t| t.mm())
                .max();
            let trace = crate::observe("step.trace", &id.index(), self.dec, |dec| {
                let geom = self.model.geom();
                catallax_intersect::trace_within(geom, source.curve, from, to, within, dec)
            })?
            .value;
            let (fit, spans) = if capture || pipe_section {
                let (fit, spans) = crate::observe("step.fit", &id.index(), self.dec, |dec| {
                    crate::fit::fit_with_ranges(
                        &trace,
                        &start.point,
                        &end.point,
                        source.sense == Sense::Reversed,
                        self.options,
                        dec,
                        order,
                    )
                })?;
                (fit, Some(spans))
            } else {
                (
                    crate::observe("step.fit", &id.index(), self.dec, |dec| {
                        crate::fit::fit(
                            &trace,
                            &start.point,
                            &end.point,
                            source.sense == Sense::Reversed,
                            self.options,
                            dec,
                            order,
                        )
                    })?,
                    None,
                )
            };
            if pipe_section {
                end_pcurve = Some(self.pipe_end_pcurve(
                    id,
                    &trace,
                    &fit,
                    spans.as_ref().expect("pipe section fitting ranges"),
                )?);
            }
            let points = fit
                .points
                .iter()
                .map(|p| self.point_entity(p))
                .collect::<Vec<_>>();
            let knots = fit
                .knots
                .iter()
                .map(|k| number::rational(k, self.digits()).text)
                .collect::<Vec<_>>()
                .join(",");
            let multiplicities = fit
                .multiplicities
                .iter()
                .map(usize::to_string)
                .collect::<Vec<_>>()
                .join(",");
            let curve = self.graph.add(
                "B_SPLINE_CURVE_WITH_KNOTS",
                vec![
                    text("''"),
                    text(fit.degree.to_string()),
                    refs(points),
                    text(".UNSPECIFIED."),
                    boolean(start.id == end.id),
                    boolean(false),
                    text(format!("({multiplicities})")),
                    text(format!("({knots})")),
                    text(".UNSPECIFIED."),
                ],
            );
            if let Some(spans) = spans.filter(|_| capture) {
                geometry = Some(charts::Geometry::spline(&fit, trace, spans));
            }
            self.report.approximated_curves += 1;
            (curve, fit.bounds, true, fit.error)
        };
        let mut own: Vec<Id> = self.rail_pcurve(id)?.or(end_pcurve).into_iter().collect();
        own.extend(generators);
        let curve = if let Some(ring) = self
            .bands
            .rings
            .get(&id)
            .or_else(|| self.bands.arcs.get(&id))
            .cloned()
        {
            self.ring_curve(curve, &bounds, &ring, error)?
        } else if let Some(geometry) = geometry.as_ref() {
            self.chart_edge(
                id,
                charts::EdgeInput {
                    curve,
                    geometry,
                    bounds: &bounds,
                    error: &error,
                    same,
                    extra: own,
                },
                topology,
            )?
        } else {
            self.deviation(error);
            if own.is_empty() {
                curve
            } else {
                self.graph.add(
                    "SURFACE_CURVE",
                    vec![text("''"), curve.into(), refs(own), text(".CURVE_3D.")],
                )
            }
        };
        let edge = Rc::new(Edge {
            rest: None,
            id: self.edge_entity(start.id, end.id, curve, same),
            bounds,
        });
        topology.edges.insert(id, edge.clone());
        Ok(edge)
    }

    fn oriented(&mut self, edge: Id, same: bool) -> Id {
        self.graph.add(
            "ORIENTED_EDGE",
            vec![text("''"), text("*"), text("*"), edge.into(), boolean(same)],
        )
    }

    fn pcurve_line(
        &mut self,
        surface: Id,
        context: Id,
        origin: [&str; 2],
        direction: &'static str,
    ) -> Id {
        let point = self.graph.add(
            "CARTESIAN_POINT",
            vec![text("''"), text(format!("({},{})", origin[0], origin[1]))],
        );
        let direction = self
            .graph
            .add("DIRECTION", vec![text("''"), text(direction)]);
        let vector = self
            .graph
            .add("VECTOR", vec![text("''"), direction.into(), text("1.")]);
        let line = self
            .graph
            .add("LINE", vec![text("''"), point.into(), vector.into()]);
        let representation = self.graph.add(
            "DEFINITIONAL_REPRESENTATION",
            vec![text("''"), refs([line]), context.into()],
        );
        self.graph.add(
            "PCURVE",
            vec![text("''"), surface.into(), representation.into()],
        )
    }

    fn parameter_context(&mut self) -> Id {
        self.graph.add(
            "GEOMETRIC_REPRESENTATION_CONTEXT",
            vec![text("''"), text("''"), text("2")],
        )
    }

    fn surface_error(&self, id: SurfaceId, bounds: &RationalBox) -> Rational {
        let surface = &self.surfaces[&id];
        let extent = (0..3).fold(Rational::zero(), |sum, i| {
            sum + (&bounds[i][0] - &surface.origin[i][1])
                .abs()
                .max((&bounds[i][1] - &surface.origin[i][0]).abs())
        });
        &surface.base_error + &(&surface.extent_error * &extent)
    }

    fn band_period(&mut self) -> Result<Rc<Number>, Refusal> {
        if let Some(period) = &self.band_period {
            return Ok(period.clone());
        }
        let precision = number::work_precision(
            self.dec.policy(),
            self.digits().saturating_mul(4).saturating_add(32),
            2,
        )
        .ok_or_else(|| number::budget("no work available for the band's period"))?;
        let pi = catallax_numbers::Ball::pi_checked(precision, self.dec)?;
        let period = Rc::new(number::certified(
            number::rounded(&pi.lo().mul_pow2(1), &pi.hi().mul_pow2(1), self.digits()),
            self.digits(),
        )?);
        self.band_period = Some(period.clone());
        Ok(period)
    }

    fn quarter_turns(&mut self, turns: i64) -> Result<Number, Refusal> {
        let precision = number::work_precision(
            self.dec.policy(),
            self.digits().saturating_mul(4).saturating_add(32),
            2,
        )
        .ok_or_else(|| number::budget("no work available for a quarter turn"))?;
        let pi = catallax_numbers::Ball::pi_checked(precision, self.dec)?;
        let turn = catallax_numbers::Ball::from_rational(
            &Rational::from_ratio(turns, 2).expect("nonzero denominator"),
            precision,
        );
        number::certified(
            number::ball_number(&(&pi * &turn), self.digits()),
            self.digits(),
        )
    }

    fn tube_angle(&mut self, tube: &crate::band::Tube) -> Result<Number, Refusal> {
        let precision = number::work_precision(
            self.dec.policy(),
            self.digits().saturating_mul(4).saturating_add(32),
            4,
        )
        .ok_or_else(|| number::budget("no work available for a tube angle"))?;
        let pi = catallax_numbers::Ball::pi_checked(precision, self.dec)?;
        let height = self.dec.enclose_at(&tube.height, precision)?;
        let across = self.dec.enclose_at(&tube.across, precision)?;
        let sign = |value: &Real, dec: &mut Decider| match dec.sign(value) {
            Outcome::Proven(sign) => Ok(Some(sign)),
            Outcome::ProvenCoincident(_) => Ok(None),
            Outcome::Refused(refusal) => Err(refusal),
            Outcome::NotExact(e) => Err(Refusal::from(e)),
        };
        let turn = i64::from(tube.wraps) * 4;
        // An angle on an axis is a quarter turn, written exactly.
        match (sign(&tube.height, self.dec)?, sign(&tube.across, self.dec)?) {
            (None, Some(StrictSign::Positive)) => return self.quarter_turns(turn),
            (Some(StrictSign::Positive), None) => return self.quarter_turns(turn + 1),
            (None, Some(StrictSign::Negative)) => return self.quarter_turns(turn + 2),
            (Some(StrictSign::Negative), None) => return self.quarter_turns(turn + 3),
            (None, None) => return Err(number::budget("a tube angle needs a nonzero radius")),
            _ => {}
        }
        // `atan2(height, across)` in `[0, 2 pi)`.
        let mut angle = match sign(&tube.across, self.dec)? {
            Some(StrictSign::Positive) => {
                let base = height
                    .checked_div(&across)
                    .ok_or_else(|| number::budget("a tube angle needs a nonzero run"))?
                    .atan_checked(self.dec)?;
                if sign(&tube.height, self.dec)? == Some(StrictSign::Negative) {
                    &base + &(&pi + &pi)
                } else {
                    base
                }
            }
            Some(StrictSign::Negative) => {
                let base = height
                    .checked_div(&across)
                    .ok_or_else(|| number::budget("a tube angle needs a nonzero run"))?
                    .atan_checked(self.dec)?;
                &base + &pi
            }
            None => unreachable!("quarter turns are written exactly"),
        };
        if tube.wraps {
            angle = &angle + &(&pi + &pi);
        }
        number::certified(number::ball_number(&angle, self.digits()), self.digits())
    }

    fn ring_curve(
        &mut self,
        curve: Id,
        bounds: &RationalBox,
        ring: &crate::band::Ring,
        error: Rational,
    ) -> Result<Id, Refusal> {
        let context = self.parameter_context();
        let period = self.band_period()?;
        let mut pcurves = Vec::with_capacity(ring.associations.len());
        for association in &ring.associations {
            self.surface(association.surface)?;
            let v = match &association.v {
                crate::band::Parameter::Exact(v) => number::real(v, self.digits(), self.dec)?,
                crate::band::Parameter::QuarterTurns(turns) => self.quarter_turns(*turns)?,
                crate::band::Parameter::Tube(tube) => self.tube_angle(tube)?,
            };
            let surface = self.surfaces[&association.surface].id;
            pcurves.push(self.pcurve_line(
                surface,
                context,
                [
                    if association.increasing {
                        "0."
                    } else {
                        &period.text
                    },
                    &v.text,
                ],
                if association.increasing {
                    "(1.,0.)"
                } else {
                    "(-1.,0.)"
                },
            ));
            let axial_error = &v.error * &number::upper(&association.v_scale, self.dec)?;
            let angular_error = if association.increasing {
                Rational::zero()
            } else {
                &period.error * &number::upper(&ring.radius, self.dec)?
            };
            self.deviation(
                &error
                    + &(&axial_error
                        + &angular_error
                        + self.surface_error(association.surface, bounds)),
            );
        }
        Ok(self.graph.add(
            "SURFACE_CURVE",
            vec![text("''"), curve.into(), refs(pcurves), text(".CURVE_3D.")],
        ))
    }

    fn band_loop(
        &mut self,
        band: &crate::band::Band,
        topology: &mut Topology,
    ) -> Result<(Id, RationalBox), Refusal> {
        let mut rings = Vec::with_capacity(band.edges.len());
        for edge in &band.edges {
            rings.push(self.edge(*edge, topology)?);
        }
        let mut bounds = None;
        for ring in &rings {
            include_bounds(&mut bounds, &ring.bounds);
        }
        let mut chain_uses = Vec::new();
        if let Some(chain) = &band.chain {
            for (edge, same) in &chain.uses {
                let edge = self.edge(*edge, topology)?;
                include_bounds(&mut bounds, &edge.bounds);
                chain_uses.push((edge.id, *same));
            }
        }
        let bounds = bounds.unwrap();
        let high = band.edges.len() - 1;
        let chain_vertex = band
            .chain
            .as_ref()
            .map(|chain| self.vertex(chain.vertex, topology))
            .transpose()?;
        let chain_high = band.chain.as_ref().is_some_and(|chain| !chain.at_low);
        let b = if chain_high {
            chain_vertex.clone().unwrap()
        } else {
            topology.ring_vertices[&band.edges[high]].clone()
        };
        // A band ending at its cone's apex starts its seam there, as the
        // written cone's v origin. Its loop then has no low ring.
        let (a, origin) = if let Some(chain) = band.chain.as_ref().filter(|chain| chain.at_low) {
            let origin = self
                .model
                .geom()
                .position(self.model.vertex(chain.vertex).point);
            (chain_vertex.unwrap(), origin)
        } else if let Some(apex) = band.apex {
            let vertex = self.vertex(apex, topology)?;
            let origin = self.model.geom().position(self.model.vertex(apex).point);
            (vertex, origin)
        } else {
            (
                topology.ring_vertices[&band.edges[0]].clone(),
                self.bands.rings[&band.edges[0]].origin.clone(),
            )
        };
        let form = match self.model.geom().surface(band.surface) {
            // The tube circle's angle is the torus v parameter. A band at
            // other tube angles starts its seam on its low ring, so the seam's
            // own parameter starts there and never wraps across the period.
            Surface::Torus(Torus {
                center,
                major,
                minor,
                ..
            })
            | Surface::TorusSheet(TorusSheet {
                center,
                major,
                minor,
                ..
            }) => {
                let reference = self.bands.references[&band.surface].clone();
                let start = match &band.tube_start {
                    Some(tube) => reference
                        .scaled(&tube.across)
                        .plus(&band.seam_direction.scaled(&tube.height))
                        .scaled(&(&Real::one() / minor)),
                    None => reference.clone(),
                };
                CurveForm::Circle {
                    center: number::point_plus(center, &reference, major),
                    normal: reference.cross(&band.seam_direction),
                    radius_sq: minor * minor,
                    ref_dir: start,
                }
            }
            _ => CurveForm::Line {
                origin,
                dir: band.seam_direction.clone(),
            },
        };
        let curve = self.curve_geometry(&form, false)?.unwrap().curve;
        if curve.line_origin.is_some() {
            check_written_line(&a.point, &b.point)?;
        }
        let period = self.band_period()?;
        let v = match &band.tube_start {
            Some(tube) => self.tube_angle(tube)?,
            None => number::real(&band.low_v, self.digits(), self.dec)?,
        };
        self.surface(band.surface)?;
        let surface = self.surfaces[&band.surface].id;
        let context = self.parameter_context();
        let pcurves = [&period.text[..], "0."]
            .map(|u| self.pcurve_line(surface, context, [u, &v.text], "(0.,1.)"));
        let seam_curve = self.graph.add(
            "SEAM_CURVE",
            vec![
                text("''"),
                curve.id.into(),
                refs(pcurves),
                text(".CURVE_3D."),
            ],
        );
        let seam = self.edge_entity(a.id, b.id, seam_curve, true);
        self.report.added_edges += 1;
        let seam_error = if let Some(origin) = curve.line_origin.as_ref() {
            let extent = a.point.extent(origin).max(b.point.extent(origin));
            (&curve.error + &(&extent * &curve.aspect)) * Rational::from_i64(2)
                + a.point.error().max(b.point.error())
        } else {
            arc_error(&curve, &a, &b)
        };
        let parameter_error = &number::upper(&band.radius_bound, self.dec)? * &period.error
            + &v.error * &number::upper(&band.v_scale, self.dec)?;
        self.deviation(seam_error + parameter_error + self.surface_error(band.surface, &bounds));
        if matches!(
            self.model.geom().surface(band.surface),
            Surface::TorusSheet(_)
        ) {
            // Both the written points and their carrier axis need rounding clearance.
            let error = Real::from_rational(&self.report.max_deviation * &Rational::from_i64(2));
            for edge in &band.edges {
                match self.dec.sign(&(&self.bands.rings[edge].radius - &error)) {
                    Outcome::Proven(StrictSign::Positive) => {}
                    Outcome::Refused(refusal) => return Err(refusal),
                    other => {
                        return Err(number::budget(
                            "no certified radial clearance for a rounded torus sheet band",
                        )
                        .keeping_undecided(other));
                    }
                }
            }
            let low = &self.bands.rings[&band.edges[0]].origin;
            let high = &self.bands.rings[&band.edges[1]].origin;
            let separation = low.minus(high).norm_squared() - error.square();
            match self.dec.sign(&separation) {
                Outcome::Proven(StrictSign::Positive) => {}
                Outcome::Refused(refusal) => return Err(refusal),
                other => {
                    return Err(number::budget(
                        "no certified endpoint separation for a rounded torus sheet band",
                    )
                    .keeping_undecided(other));
                }
            }
        }
        let mut uses = if chain_high {
            chain_uses.clone()
        } else {
            vec![(rings[high].id, !band.forward[high])]
        };
        uses.push((seam, false));
        if band.chain.as_ref().is_some_and(|chain| chain.at_low) {
            uses.extend(chain_uses);
        } else if band.apex.is_none() {
            uses.push((rings[0].id, band.forward[0]));
        }
        uses.push((seam, true));
        let uses: Vec<_> = uses
            .into_iter()
            .map(|(edge, same)| self.oriented(edge, same))
            .collect();
        Ok((
            self.graph.add("EDGE_LOOP", vec![text("''"), refs(uses)]),
            bounds,
        ))
    }

    fn added_seam(
        &mut self,
        form: &CurveForm,
        vertex: &Vertex,
        surface: Id,
        period: &str,
        along_u: bool,
        parameter_error: &Rational,
    ) -> Result<Id, Refusal> {
        let curve = self.curve_geometry(form, false)?.unwrap().curve;
        self.deviation(&arc_error(&curve, vertex, vertex) + parameter_error);
        let context = self.graph.add(
            "GEOMETRIC_REPRESENTATION_CONTEXT",
            vec![text("''"), text("''"), text("2")],
        );
        let pcurves = [period, "0."].map(|offset| {
            let point = self.graph.add(
                "CARTESIAN_POINT",
                vec![
                    text("''"),
                    text(if along_u {
                        format!("(0.,{offset})")
                    } else {
                        format!("({offset},0.)")
                    }),
                ],
            );
            let direction = self.graph.add(
                "DIRECTION",
                vec![
                    text("''"),
                    text(if along_u { "(1.,0.)" } else { "(0.,1.)" }),
                ],
            );
            let vector = self
                .graph
                .add("VECTOR", vec![text("''"), direction.into(), text("1.")]);
            let line = self
                .graph
                .add("LINE", vec![text("''"), point.into(), vector.into()]);
            let representation = self.graph.add(
                "DEFINITIONAL_REPRESENTATION",
                vec![text("''"), refs([line]), context.into()],
            );
            self.graph.add(
                "PCURVE",
                vec![text("''"), surface.into(), representation.into()],
            )
        });
        let seam = self.graph.add(
            "SEAM_CURVE",
            vec![
                text("''"),
                curve.id.into(),
                refs(pcurves),
                text(".CURVE_3D."),
            ],
        );
        self.report.added_edges += 1;
        Ok(self.edge_entity(vertex.id, vertex.id, seam, true))
    }

    fn loopless(&mut self, id: SurfaceId) -> Result<Id, Refusal> {
        self.surface(id)?;
        let surface = self.surfaces[&id].id;
        match self.model.geom().surface(id) {
            Surface::Sphere(s) => {
                // A sole vertex_loop denotes the surface's complete natural
                // domain, including its seam and both singular pole edges.
                let axis = number::unit(&s.axis);
                let low = number::point_plus(&s.center, &axis, &(-&s.radius));
                let vertex = self.added_vertex(&low)?;
                Ok(self
                    .graph
                    .add("VERTEX_LOOP", vec![text("''"), vertex.id.into()]))
            }
            Surface::Torus(s) => {
                let radial = number::unit(&s.ref_dir);
                let center = number::point_plus(&s.center, &radial, &s.major);
                let radius = &s.major + &s.minor;
                let origin = number::point_plus(&s.center, &radial, &radius);
                let vertex = self.added_vertex(&origin)?;
                let normal = s.axis.cross(&s.ref_dir).scaled(&Real::from_i64(-1));
                let precision = number::work_precision(
                    self.dec.policy(),
                    self.digits().saturating_mul(4).saturating_add(32),
                    2,
                )
                .ok_or_else(|| number::budget("no work available for the torus's period"))?;
                let pi = catallax_numbers::Ball::pi_checked(precision, self.dec)?;
                let period = number::certified(
                    number::rounded(&pi.lo().mul_pow2(1), &pi.hi().mul_pow2(1), self.digits()),
                    self.digits(),
                )?;
                // The surface map is Lipschitz in either angle with constant
                // R+r. Include decimal period rounding in each seam's bound.
                let parameter_error = &number::upper(&radius, self.dec)? * &period.error;
                let tube = self.added_seam(
                    &CurveForm::Circle {
                        center,
                        normal,
                        radius_sq: &s.minor * &s.minor,
                        ref_dir: s.ref_dir.clone(),
                    },
                    &vertex,
                    surface,
                    &period.text,
                    false,
                    &parameter_error,
                )?;
                let equator = self.added_seam(
                    &CurveForm::Circle {
                        center: s.center.clone(),
                        normal: s.axis.clone(),
                        radius_sq: &radius * &radius,
                        ref_dir: s.ref_dir.clone(),
                    },
                    &vertex,
                    surface,
                    &period.text,
                    true,
                    &parameter_error,
                )?;
                let oriented = [
                    (equator, false),
                    (tube, false),
                    (equator, true),
                    (tube, true),
                ]
                .map(|(edge, same)| self.oriented(edge, same));
                Ok(self
                    .graph
                    .add("EDGE_LOOP", vec![text("''"), refs(oriented)]))
            }
            _ => Err(unsupported()),
        }
    }

    fn surface(&mut self, id: SurfaceId) -> Result<(), Refusal> {
        if self.surfaces.contains_key(&id) {
            return Ok(());
        }
        let surface = self.model.geom().surface(id);
        if matches!(
            surface,
            Surface::BSpline(catallax_shapes::SplineSupport::BezierExtrusion(_))
        ) {
            self.wall(id)?;
            return Ok(());
        }
        if matches!(
            surface,
            Surface::BSpline(_) | Surface::Charted(catallax_shapes::ChartedSurface::Spline(_))
        ) {
            self.written_envelope(id)?;
            return Ok(());
        }
        if let Surface::EllipticCylinder(s) = surface {
            let major = number::real(&number::sqrt_real(&s.major_sq), self.digits(), self.dec)?;
            let minor = number::real(&number::sqrt_real(&s.minor_sq), self.digits(), self.dec)?;
            let capture = self
                .chart_state
                .as_ref()
                .is_some_and(|state| state.plan.surfaces.contains(&id));
            let product = self.ellipse(
                &s.origin,
                &s.axis,
                &s.major_dir,
                major,
                Some(minor),
                capture,
            )?;
            let ellipse = product.curve;
            if let Some(crate::pcurve::Curve::Ellipse {
                placement,
                major,
                minor,
            }) = product.written
            {
                self.chart_state
                    .as_mut()
                    .expect("captured chart surface")
                    .surfaces
                    .insert(
                        id,
                        std::sync::Arc::new(crate::pcurve::Surface {
                            placement,
                            parameters: crate::pcurve::SurfaceParameters::EllipticCylinder {
                                major,
                                minor,
                            },
                        }),
                    );
            }
            let axis = number::direction(&s.axis, self.digits(), self.dec)?;
            let direction = self.direction_entity(&axis);
            let vector = self
                .graph
                .add("VECTOR", vec![text("''"), direction.into(), text("1.")]);
            let entity = self.graph.add(
                "SURFACE_OF_LINEAR_EXTRUSION",
                vec![text("''"), ellipse.id.into(), vector.into()],
            );
            let origin = self.origin_bounds(&s.origin)?;
            self.surfaces.insert(
                id,
                SurfaceGeometry {
                    id: entity,
                    origin,
                    base_error: ellipse.error,
                    extent_error: axis.error() * Rational::from_i64(2),
                },
            );
            return Ok(());
        }
        let capture = self
            .chart_state
            .as_ref()
            .is_some_and(|state| state.plan.surfaces.contains(&id));
        let aside = self.balls.get(&id).cloned();
        let (origin, axis, reference, name, sizes) = match surface {
            Surface::Plane(s) => (&s.origin, &s.normal, &s.ref_dir, "PLANE", vec![]),
            Surface::Cylinder(s) => (
                &s.origin,
                &s.axis,
                &s.ref_dir,
                "CYLINDRICAL_SURFACE",
                vec![s.radius()],
            ),
            Surface::Cone(s) => (&s.apex, &s.axis, &s.ref_dir, "CONICAL_SURFACE", vec![]),
            Surface::Sphere(s) => {
                let [axis, reference] = match &aside {
                    Some([axis, reference]) if !capture => [axis, reference],
                    _ => [&s.axis, &s.ref_dir],
                };
                let sizes = vec![s.radius.clone()];
                (&s.center, axis, reference, "SPHERICAL_SURFACE", sizes)
            }
            Surface::Torus(s) => (
                &s.center,
                &s.axis,
                &s.ref_dir,
                "TOROIDAL_SURFACE",
                vec![s.major.clone(), s.minor.clone()],
            ),
            Surface::TorusSheet(s) => (
                &s.center,
                &s.axis,
                &s.ref_dir,
                "TOROIDAL_SURFACE",
                vec![s.major.clone(), s.minor.clone()],
            ),
            _ => return Err(unsupported()),
        };
        let placement = if let Some(reference) = self.bands.references.get(&id).cloned() {
            self.placement(origin, axis, &reference, capture)?
        } else {
            self.placement(origin, axis, reference, capture)?
        };
        let mut base_error = placement.origin.error();
        let mut extent_error = placement.error.clone();
        let mut fields = vec![text("''"), placement.id.into()];
        let mut parameters = None;
        let mut name = name;
        let mut written = Vec::with_capacity(sizes.len());
        for size in &sizes {
            let n = number::real(size, self.digits(), self.dec)?;
            base_error = &base_error + &n.error;
            written.push(n.value);
            fields.push(text(n.text));
        }
        // A tube wider than its core circle crosses itself on the axis, and only
        // this name says that the outer part is meant.
        if let (Surface::TorusSheet(_), [major, minor]) = (surface, written.as_slice())
            && major < minor
        {
            name = "DEGENERATE_TOROIDAL_SURFACE";
            fields.push(text(".T."));
        }
        if capture && !written.is_empty() {
            parameters = Some(match (surface, written.as_slice()) {
                (Surface::Cylinder(_), [radius]) => crate::pcurve::SurfaceParameters::Cylinder {
                    radius: radius.clone(),
                },
                (Surface::Sphere(_), [radius]) => crate::pcurve::SurfaceParameters::Sphere {
                    radius: radius.clone(),
                },
                (Surface::Torus(_) | Surface::TorusSheet(_), [major, minor]) => {
                    crate::pcurve::SurfaceParameters::Torus {
                        major: major.clone(),
                        minor: minor.clone(),
                    }
                }
                _ => unreachable!(
                    "captured surface sizes are not cylindrical, spherical or toroidal"
                ),
            });
        }
        match surface {
            Surface::Sphere(s) => {
                base_error = base_error + &number::upper(&s.radius, self.dec)? * &extent_error;
                extent_error = Rational::zero();
            }
            Surface::Torus(Torus { major, minor, .. })
            | Surface::TorusSheet(TorusSheet { major, minor, .. }) => {
                base_error =
                    base_error + &number::upper(&(major + minor), self.dec)? * &extent_error;
                extent_error = Rational::zero();
            }
            Surface::Cylinder(s) => {
                base_error = base_error + &number::upper(&s.radius(), self.dec)? * &extent_error
            }
            Surface::Cone(s) => {
                let p = number::work_precision(
                    self.dec.policy(),
                    self.digits().saturating_mul(4).saturating_add(32),
                    2,
                )
                .ok_or_else(|| number::budget("no work available for the cone's arctangent"))?;
                let angle = self.dec.enclose_at(&s.slope, p)?.atan_checked(self.dec)?;
                // Rounding down keeps the written half-angle strictly acute,
                // including at one digit and for nearly flat cones.
                let n =
                    number::certified(number::floor_ball(&angle, self.digits()), self.digits())?;
                extent_error = (&extent_error + &n.error)
                    * (Rational::one() + number::upper(&s.slope, self.dec)?);
                if capture {
                    parameters = Some(crate::pcurve::SurfaceParameters::Cone {
                        angle: n.value.clone(),
                    });
                }
                fields.push(text("0."));
                fields.push(text(n.text));
            }
            _ => {}
        }
        if let Some(parameters) = parameters {
            self.chart_state
                .as_mut()
                .expect("captured chart surface")
                .surfaces
                .insert(
                    id,
                    std::sync::Arc::new(crate::pcurve::Surface {
                        placement: placement.written.expect("captured chart placement"),
                        parameters,
                    }),
                );
        }
        let geometry = SurfaceGeometry {
            id: self.graph.add(name, fields),
            origin: self.origin_bounds(origin)?,
            base_error,
            extent_error,
        };
        self.surfaces.insert(id, geometry);
        Ok(())
    }

    /// The directions to write a ball with when a ring of one or two edges of a face has a
    /// corner on its pole. Such a ring goes from one side of the parameters to the other and
    /// comes back along the pole, so OpenCASCADE takes what it cuts off for the face. A ball
    /// is the same about every axis, and about one that no such corner is on the ring closes
    /// in the parameters. A ring of more edges has one along a meridian, and is read right.
    fn turned_ball(
        &self,
        face: &catallax_topology::Face,
        written: &Topology,
    ) -> Option<[Vector3; 2]> {
        let Surface::Sphere(ball) = self.model.geom().surface(face.surface) else {
            return None;
        };
        let unit = |[x, y, z]: [f64; 3]| {
            let long = (x * x + y * y + z * z).sqrt();
            [x / long, y / long, z / long]
        };
        let centre = [&ball.center.x, &ball.center.y, &ball.center.z].map(Real::to_f64);
        let mut corners = Vec::new();
        for ring in &face.loops {
            let Loop::Coedges(coedges) = self.model.loop_(*ring) else {
                continue;
            };
            if coedges.len() > 2 {
                continue;
            }
            for coedge in coedges {
                let edge = self.model.coedge(*coedge).edge;
                let ends = [self.model.edge(edge).start, self.model.edge(edge).end];
                let ends = ends.into_iter().flatten();
                // The writer gives an edge that is a whole ring its corner.
                let ends = (ends.filter_map(|corner| written.vertices.get(&corner)))
                    .chain(written.ring_vertices.get(&edge));
                for corner in ends {
                    let place = (corner.point.xyz.each_ref()).map(|n| n.value.to_f64_nearest());
                    corners.push(unit(std::array::from_fn(|i| place[i] - centre[i])));
                }
            }
        }
        let on = |axis: &Vector3| {
            let axis = unit([&axis.x, &axis.y, &axis.z].map(Real::to_f64));
            corners.iter().any(|corner| {
                let along: f64 = (0..3).map(|i| corner[i] * axis[i]).sum();
                let off = |i: usize| corner[i] - along * axis[i];
                off(0).abs().max(off(1).abs()).max(off(2).abs()) <= 1e-6
            })
        };
        if !on(&ball.axis) {
            return None;
        }
        let across = ball.axis.cross(&ball.ref_dir);
        [&ball.ref_dir, &across]
            .into_iter()
            .find(|axis| !on(axis))
            .map(|axis| [axis.clone(), ball.axis.clone()])
    }

    fn origin_bounds(&mut self, point: &Point3) -> Result<RationalBox, Refusal> {
        let mut result = std::array::from_fn(|_| [Rational::zero(), Rational::zero()]);
        for (output, value) in result.iter_mut().zip([&point.x, &point.y, &point.z]) {
            if let Some(value) = value.rational_ref() {
                *output = [value.clone(), value.clone()];
            } else {
                let value = number::real(value, self.digits(), self.dec)?;
                *output = [&value.value - &value.error, &value.value + &value.error];
            }
        }
        Ok(result)
    }

    /// Writes a face. A refusal for want of a STEP form names the face.
    fn face(&mut self, id: FaceId, reverse: bool, topology: &mut Topology) -> Result<Id, Refusal> {
        self.face_entity(id, reverse, topology).map_err(|refusal| {
            if refusal.code != "step.unsupported-geometry" {
                return refusal;
            }
            let kind = self
                .model
                .geom()
                .surface(self.model.face(id).surface)
                .kind();
            let made = self
                .model
                .face_origins(id)
                .first()
                .map_or_else(String::new, |origin| {
                    format!(", {} of `{}`", origin.role.name(), origin.step)
                });
            Refusal::new(
                refusal.code,
                format!("face {} ({kind:?}{made}): {}", id.index(), refusal.detail),
            )
        })
    }

    fn face_entity(
        &mut self,
        id: FaceId,
        reverse: bool,
        topology: &mut Topology,
    ) -> Result<Id, Refusal> {
        let face = self.model.face(id).clone();
        let mut bounds = Vec::new();
        let mut boundary_extent: Option<RationalBox> = None;
        let partial_pipe_same = self.partial_pipe_sense(id)?;
        let mut pipe_same = partial_pipe_same.map(|same| same != reverse);
        if let Some(pipe) = self
            .rolling_pipe(id)
            .filter(|_| partial_pipe_same.is_none())
        {
            let (loop_entity, extent, same) = self.pipe_loop(id, &pipe, topology)?;
            boundary_extent = Some(extent);
            let same = same != reverse;
            pipe_same = Some(same);
            bounds.push(self.graph.add(
                "FACE_BOUND",
                vec![text("''"), loop_entity.into(), boolean(same)],
            ));
        } else if let Some(band) = self.ring_band(id) {
            let (loop_entity, extent, same) = self.saddle_loop(id, &band, topology)?;
            boundary_extent = Some(extent);
            let same = same != reverse;
            pipe_same = Some(same);
            bounds.push(self.graph.add(
                "FACE_BOUND",
                vec![text("''"), loop_entity.into(), boolean(same)],
            ));
        } else if let Some(rows) = self.rational_faces.get(&id).copied() {
            let (loop_entity, extent) = self.rational_loop(rows, topology)?;
            boundary_extent = Some(extent);
            let same = (face.sense == Sense::Same) != reverse;
            pipe_same = Some(same);
            bounds.push(self.graph.add(
                "FACE_BOUND",
                vec![text("''"), loop_entity.into(), boolean(same)],
            ));
        } else if let Some(rows) = self.linear_faces.get(&id).copied() {
            let (loop_entity, extent) = self.linear_loop(rows, topology)?;
            boundary_extent = Some(extent);
            let same = (face.sense == Sense::Same) != reverse;
            pipe_same = Some(same);
            bounds.push(self.graph.add(
                "FACE_BOUND",
                vec![text("''"), loop_entity.into(), boolean(same)],
            ));
        } else if let Some(rows) = self.mitre_faces.get(&id).copied() {
            let (loop_entity, extent) = self.mitre_loop(rows, topology)?;
            boundary_extent = Some(extent);
            // The face's sense is its side of the ball, which a reflection
            // keeps while it turns the chart's normal toward the ball.
            let same = ((face.sense == Sense::Same) != reverse) != self.mitre_reversing(id)?;
            pipe_same = Some(same);
            bounds.push(self.graph.add(
                "FACE_BOUND",
                vec![text("''"), loop_entity.into(), boolean(same)],
            ));
        } else if let Some(band) = self.bands.faces.get(&id).cloned() {
            let (loop_entity, extent) = self.band_loop(&band, topology)?;
            boundary_extent = Some(extent);
            bounds.push(self.graph.add(
                "FACE_BOUND",
                // Keep the chart walk CCW and reverse the bound together with
                // the face, as the native writer does for cylindrical holes.
                vec![
                    text("''"),
                    loop_entity.into(),
                    boolean((face.sense == Sense::Same) != reverse),
                ],
            ));
        } else {
            for loop_id in &face.loops {
                let loop_entity = match self.model.loop_(*loop_id).clone() {
                    Loop::Vertex(v) => {
                        let vertex = self.vertex(v, topology)?;
                        include_bounds(&mut boundary_extent, &point_bounds(&vertex.point));
                        self.graph
                            .add("VERTEX_LOOP", vec![text("''"), vertex.id.into()])
                    }
                    Loop::Coedges(coedges) => {
                        let mut oriented = Vec::new();
                        for coedge in coedges {
                            let coedge = self.model.coedge(coedge);
                            let edge = self.edge(coedge.edge, topology)?;
                            include_bounds(&mut boundary_extent, &edge.bounds);
                            let forward = coedge.sense == Sense::Same;
                            let mut parts = vec![edge.id];
                            parts.extend(edge.rest);
                            if !forward {
                                parts.reverse();
                            }
                            for part in parts {
                                oriented.push(self.oriented(part, forward));
                            }
                        }
                        self.graph
                            .add("EDGE_LOOP", vec![text("''"), refs(oriented)])
                    }
                };
                bounds.push(self.graph.add(
                    "FACE_BOUND",
                    vec![text("''"), loop_entity.into(), boolean(!reverse)],
                ));
            }
        }
        if face.loops.is_empty() {
            let loop_entity = self.loopless(face.surface)?;
            // A torus's synthetic seam wire follows the natural surface sense.
            // Its bound must follow the material face, including a cavity wall.
            let same = if matches!(self.model.geom().surface(face.surface), Surface::Torus(_)) {
                (face.sense == Sense::Same) != reverse
            } else {
                !reverse
            };
            bounds.push(self.graph.add(
                "FACE_BOUND",
                vec![text("''"), loop_entity.into(), boolean(same)],
            ));
        }
        if let Some(turned) = self.turned_ball(&face, topology) {
            self.balls.insert(face.surface, turned);
        }
        self.surface(face.surface)?;
        let surface = &self.surfaces[&face.surface];
        let extent = boundary_extent.map_or_else(Rational::zero, |bounds| {
            (0..3).fold(Rational::zero(), |s, i| {
                s + (&bounds[i][0] - &surface.origin[i][1])
                    .abs()
                    .max((&bounds[i][1] - &surface.origin[i][0]).abs())
            })
        });
        let error = &surface.base_error
            + &(&surface.extent_error * &extent)
            + self.face_errors.get(&id).cloned().unwrap_or_default();
        let surface_id = surface.id;
        self.deviation(error);
        let name = self.face_name(id);
        self.report.faces += 1;
        let written = self.graph.add(
            "ADVANCED_FACE",
            vec![
                name,
                refs(bounds),
                surface_id.into(),
                boolean(pipe_same.unwrap_or((face.sense == Sense::Same) != reverse)),
            ],
        );
        self.written_faces.entry(id).or_default().push(written);
        Ok(written)
    }

    fn shell(
        &mut self,
        id: ShellId,
        reverse: bool,
        closed: bool,
        topology: &mut Topology,
    ) -> Result<Id, Refusal> {
        let mut faces = Vec::new();
        for face in &self.model.shell(id).faces {
            let span = catallax_numbers::OperationSpan::begin(
                "brep",
                &face.index(),
                "step.face",
                self.dec,
            );
            if self
                .chart_state
                .as_ref()
                .is_some_and(|state| state.plan.faces.contains_key(face))
            {
                self.chart_faces(*face, reverse, topology, &mut faces)?;
            } else {
                faces.push(self.face(*face, reverse, topology)?);
            }
            span.finish(self.dec, None, None);
        }
        Ok(self.graph.add(
            if closed { "CLOSED_SHELL" } else { "OPEN_SHELL" },
            vec![text("''"), refs(faces)],
        ))
    }

    fn shell_closed(&self, shell: ShellId) -> bool {
        let mut uses = BTreeMap::<EdgeId, [usize; 2]>::new();
        for face in &self.model.shell(shell).faces {
            for boundary in &self.model.face(*face).loops {
                if let Loop::Coedges(coedges) = self.model.loop_(*boundary) {
                    for coedge in coedges {
                        let coedge = self.model.coedge(*coedge);
                        uses.entry(coedge.edge).or_default()
                            [usize::from(coedge.sense == Sense::Reversed)] += 1;
                    }
                }
            }
        }
        uses.values().all(|counts| *counts == [1, 1])
    }

    /// Writes the part's manufacturing information after all faces are written.
    fn annotations(
        &mut self,
        body: BodyId,
        pmi: &crate::pmi::Pmi<FaceId>,
        references: PartReferences,
    ) -> Result<Vec<Id>, Refusal> {
        pmi.validate()?;
        let digits = self.digits();
        let annotations = crate::pmi::emit(
            &mut self.graph,
            (self.model, body),
            &self.written_faces,
            references,
            pmi,
            digits,
            self.dec,
        )?;
        Ok(annotations)
    }

    pub(crate) fn build(self, bodies: &[BodyId]) -> Answered<PartDocument> {
        self.build_parts(bodies, None)
    }

    pub(crate) fn build_stand_in(
        self,
        envelope: BodyId,
        bodies: &[BodyId],
    ) -> Answered<PartDocument> {
        self.build_parts(bodies, Some(envelope))
    }

    fn build_parts(self, bodies: &[BodyId], envelope: Option<BodyId>) -> Answered<PartDocument> {
        let cut = Rc::clone(&self.cut_refusal);
        self.build_written(bodies, envelope)
            .map_err(|refusal| match cut.get() {
                Some(first) if !refusal.code.starts_with("numbers.") => {
                    let mut first = first.clone();
                    first.detail = format!(
                        "{}; as a trimmed face, {}: {}",
                        first.detail, refusal.code, refusal.detail
                    );
                    first
                }
                _ => refusal,
            })
    }

    fn build_written(
        mut self,
        bodies: &[BodyId],
        envelope: Option<BodyId>,
    ) -> Answered<PartDocument> {
        self.fillet |= bodies
            .iter()
            .copied()
            .chain(envelope)
            .flat_map(|body| self.model.faces_of_body(body))
            .any(|face| crate::trim::fillet_face(self.model, face));
        if self.fillet {
            catallax_numbers::prefer_reduced_angle_series();
            if let Some(state) = &mut self.chart_state {
                state.fillet = true;
            }
        }
        let span =
            catallax_numbers::OperationSpan::begin("brep", &"export", "step.planning", self.dec);
        let trimmed_rows = self.plan_spline_fillets(bodies.iter().copied().chain(envelope))?;
        self.plan_rational_patches(bodies.iter().copied().chain(envelope))?;
        self.plan_row_atlases(bodies.iter().copied().chain(envelope))?;
        self.register_rows(trimmed_rows)?;
        self.plan_linear_bands(bodies.iter().copied().chain(envelope))?;
        self.plan_mitre_bands(bodies.iter().copied().chain(envelope))?;
        self.plan_pipe_rails(bodies.iter().copied().chain(envelope))?;
        self.plan_saddle_rails(bodies.iter().copied().chain(envelope))?;
        self.plan_walls(bodies.iter().copied().chain(envelope));
        span.finish(self.dec, None, None);
        if self.chart_state.is_none() {
            self.bands = crate::observe("step.band-planning", &"export", self.dec, |dec| {
                crate::band::Plan::prepare(self.model, bodies.iter().copied().chain(envelope), dec)
            })?;
            // Work and precision failures cannot justify possibly unseamed legacy topology.
            // A trim passing close to a parameter pole can need many pcurve spans,
            // so try it again with every sphere on its perpendicular frame.
            if self.bands.faces.is_empty() {
                for reframe in [false, true] {
                    let mut retry_frame = false;
                    let spherical_chart = bodies.iter().copied().chain(envelope).any(|body| {
                        self.model.faces_of_body(body).into_iter().any(|face| {
                            let definition = self.model.face(face);
                            !definition.loops.is_empty()
                                && matches!(
                                    self.model.geom().surface(definition.surface),
                                    Surface::Sphere(_)
                                )
                        })
                    });
                    let coaxial_circles = spherical_chart
                        && bodies.iter().copied().chain(envelope).any(|body| {
                            self.model.faces_of_body(body).into_iter().any(|face| {
                                matches!(
                                    self.model.geom().surface(self.model.face(face).surface),
                                    Surface::Torus(_) | Surface::TorusSheet(_)
                                ) && self
                                    .model
                                    .face_origins(face)
                                    .iter()
                                    .any(|origin| origin.role.name() == "blend")
                            })
                        });
                    let charted =
                        crate::observe("step.chart-preparation", &"export", self.dec, |dec| {
                            crate::partial::prepare(
                                self.model,
                                bodies.iter().copied().chain(envelope),
                                self.options,
                                reframe,
                                &mut retry_frame,
                                dec,
                            )
                        })
                        .and_then(|prepared| {
                            let Some(mut prepared) = prepared else {
                                return Ok(None);
                            };
                            prepared.plan.coaxial_circles = coaxial_circles;
                            let (face_errors, edge_errors) =
                                prepared.errors(self.face_errors.clone(), self.edge_errors.clone());
                            let envelope = envelope.map(|_| prepared.bodies[bodies.len()]);
                            // Manufacturing information follows its faces into the
                            // charted copy, and the report names the faces it was given.
                            let pmi = self.pmi.as_ref().map(|pmi| prepared.pmi(pmi));
                            let styles = prepared.styles(&self.styles);
                            let sources = prepared.source_faces();
                            let written_sources = prepared.written_sources();
                            Exporter::new(&prepared.model, self.options, self.dec)
                                .face_regions(pmi.is_some())
                                .pmi(pmi)
                                .styles(styles)
                                .fillet_scope(self.fillet)
                                .regularizations(
                                    self.report.regularizations.clone(),
                                    face_errors,
                                    edge_errors,
                                )
                                .charts(prepared.plan)
                                .build_parts(&prepared.bodies[..bodies.len()], envelope)
                                .map(|mut answer| {
                                    for (copy, ids) in std::mem::take(&mut answer.value.faces) {
                                        let face =
                                            written_sources.get(&copy).copied().unwrap_or(copy);
                                        answer.value.faces.entry(face).or_default().extend(ids);
                                    }
                                    for region in &mut answer.value.report.face_map {
                                        if let Some(source) = sources.get(&region.face) {
                                            region.face = *source;
                                        }
                                    }
                                    Some(answer)
                                })
                        });
                    match charted {
                        Ok(Some(answer))
                            if answer.value.report.max_deviation
                                <= self.options.curve_tolerance =>
                        {
                            return Ok(answer);
                        }
                        Ok(Some(_)) => {}
                        Ok(None) if retry_frame => {}
                        Ok(None) => break,
                        Err(refusal) if !crate::partial::allowance_bound(&refusal) => {
                            break;
                        }
                        Err(refusal) => return Err(refusal),
                    }
                }
            }
        }
        let mut solids = Vec::new();
        let mut surfaces = false;
        let mut wires = false;
        for id in bodies {
            let body = self.model.body(*id);
            match body.kind {
                BodyKind::Empty => continue,
                BodyKind::Solid => {}
                BodyKind::Wire => {
                    let mut topology = Topology::default();
                    let mut sets = Vec::with_capacity(body.wires.len());
                    for wire in &body.wires {
                        let mut edges = Vec::with_capacity(wire.coedges.len());
                        for coedge in &wire.coedges {
                            let edge = self.model.coedge(*coedge).edge;
                            let edge = self.edge(edge, &mut topology)?;
                            edges.push(edge.id);
                            edges.extend(edge.rest);
                        }
                        sets.push(
                            self.graph
                                .add("CONNECTED_EDGE_SET", vec![text("''"), refs(edges)]),
                        );
                    }
                    solids.push(
                        self.graph
                            .add("EDGE_BASED_WIREFRAME_MODEL", vec![text("''"), refs(sets)]),
                    );
                    wires = true;
                    continue;
                }
                BodyKind::Surface => {
                    let mut shells = Vec::new();
                    for lump in &body.lumps {
                        let mut topology = self.topology(&self.model.lump(*lump).shells);
                        for shell in &self.model.lump(*lump).shells {
                            shells.push(self.shell(
                                *shell,
                                false,
                                self.shell_closed(*shell),
                                &mut topology,
                            )?);
                        }
                        self.finish_chart_edges(&topology)?;
                    }
                    solids.push(
                        self.graph
                            .add("SHELL_BASED_SURFACE_MODEL", vec![text("''"), refs(shells)]),
                    );
                    surfaces = true;
                    continue;
                }
                _ => return Err(Refusal::new("step.not-solid", "body is not a solid")),
            }
            for lump in &body.lumps {
                let lump = self.model.lump(*lump);
                let mut topology = self.topology(&lump.shells);
                let outer = self.shell(lump.shells[0], false, true, &mut topology)?;
                let solid = if lump.shells.len() == 1 {
                    self.graph.add(
                        "MANIFOLD_SOLID_BREP",
                        vec![
                            text(if envelope.is_some() {
                                "'unit-density mass surrogate'"
                            } else {
                                "''"
                            }),
                            outer.into(),
                        ],
                    )
                } else {
                    let mut voids = Vec::new();
                    for shell in &lump.shells[1..] {
                        let shell = self.shell(*shell, true, true, &mut topology)?;
                        voids.push(self.graph.add(
                            "ORIENTED_CLOSED_SHELL",
                            vec![text("''"), text("*"), shell.into(), boolean(false)],
                        ));
                    }
                    self.graph.add(
                        "BREP_WITH_VOIDS",
                        vec![text("''"), outer.into(), refs(voids)],
                    )
                };
                self.finish_chart_edges(&topology)?;
                solids.push(solid);
                self.report.solids += 1;
            }
        }
        if let Some(envelope) = envelope {
            let body = self.model.body(envelope);
            if body.kind != BodyKind::Solid {
                return Err(Refusal::new(
                    "step.not-solid",
                    "the source envelope must be a solid before surface-only export",
                ));
            }
            let mut shells = Vec::new();
            for lump in &body.lumps {
                let mut topology = self.topology(&self.model.lump(*lump).shells);
                for (index, shell) in self.model.lump(*lump).shells.iter().enumerate() {
                    shells.push(self.shell(*shell, index != 0, true, &mut topology)?);
                }
                self.finish_chart_edges(&topology)?;
            }
            solids.push(self.graph.add(
                "SHELL_BASED_SURFACE_MODEL",
                vec![text("'massless field envelope'"), refs(shells)],
            ));
        }
        let uncertainty = self
            .options
            .curve_tolerance
            .clone()
            .max(self.report.max_deviation.clone());
        let uncertainty = (!self.approximate_pipe_ends || envelope.is_some())
            .then(|| number::decimal(&uncertainty.to_decimal_bounds(self.digits()).1));
        let representation = if envelope.is_some() || surfaces || wires {
            if envelope.is_none() && self.report.solids == 0 && wires && !surfaces {
                "EDGE_BASED_WIREFRAME_SHAPE_REPRESENTATION"
            } else if envelope.is_none() && self.report.solids == 0 && surfaces && !wires {
                "MANIFOLD_SURFACE_SHAPE_REPRESENTATION"
            } else {
                "SHAPE_REPRESENTATION"
            }
        } else {
            BREP
        };
        let description: &[_] = if self.approximate_pipe_ends && envelope.is_none() {
            &[
                "approximate pipe end parameter maps; requested distance tolerance applies to samples and fitted components; complete_body_bound=unestablished",
            ]
        } else {
            &["catallax export"]
        };
        let preamble = Preamble::add(
            &mut self.graph,
            &self.options.product_name,
            representation,
            &solids,
            uncertainty.as_deref().map(|value| (value, PROVEN)),
            MILLI,
            false,
        );
        let mut annotations = match self.pmi.take() {
            Some(pmi) => {
                let [body] = bodies else {
                    unreachable!("PMI is written for one body")
                };
                self.annotations(*body, &pmi, preamble.references)?
            }
            None => Vec::new(),
        };
        annotations.extend(self.face_styles(preamble.references.context)?);
        let layout = preamble.layout(&self.graph, &solids, &annotations);
        let mut answer = Answer::exact(PartDocument {
            graph: self.graph,
            layout,
            references: preamble.references,
            items: solids,
            faces: self.written_faces,
            description,
            report: self.report,
            check_publish_deadline: false,
        });
        if self.approximate_pipe_ends {
            // The value is a category flag, not an invented distance bound.
            answer.marks.push(Mark::new("step.approximate-pipe-end", BoundKind::Value, Rational::one(), "numerically qualified end-section parameter maps; complete file bound unestablished"));
        }
        if answer.value.report.max_deviation > self.options.curve_tolerance {
            answer.marks.push(Mark::new(
                "step.tolerance-not-reached",
                BoundKind::Distance,
                answer.value.report.max_deviation.clone(),
                "decimal rounding or spline fitting exceeded the requested tolerance",
            ));
        }
        Ok(answer)
    }
}

fn check_written_line(start: &Point, end: &Point) -> Result<(), Refusal> {
    let length_sq = start
        .xyz
        .iter()
        .zip(&end.xyz)
        .fold(Rational::zero(), |sum, (a, b)| {
            let d = &a.value - &b.value;
            sum + &d * &d
        });
    let floor = Rational::from_ratio(1, 10_000_000).unwrap();
    if length_sq <= &floor * &floor {
        return Err(Refusal::new(
            "step.sub-tolerance-edge",
            "written straight edge is at or below the 1e-7 mm reader floor; no certified solid-preserving collapse was found",
        ));
    }
    Ok(())
}

fn unsupported() -> Refusal {
    Refusal::new(
        "step.unsupported-geometry",
        "geometry has no specified STEP form",
    )
}

fn point_bounds(point: &Point) -> RationalBox {
    point
        .xyz
        .each_ref()
        .map(|n| [&n.value - &n.error, &n.value + &n.error])
}

fn endpoint_bounds(start: &Point, end: &Point) -> RationalBox {
    let mut bounds = Some(point_bounds(start));
    include_bounds(&mut bounds, &point_bounds(end));
    bounds.unwrap()
}

fn include_bounds(bounds: &mut Option<RationalBox>, other: &RationalBox) {
    if let Some(bounds) = bounds {
        for i in 0..3 {
            bounds[i][0] = bounds[i][0].clone().min(other[i][0].clone());
            bounds[i][1] = bounds[i][1].clone().max(other[i][1].clone());
        }
    } else {
        *bounds = Some(other.clone());
    }
}

fn arc_error(curve: &Curve, start: &Vertex, end: &Vertex) -> Rational {
    if start.id == end.id {
        return curve.error.clone();
    }
    let movement = start.point.error().max(end.point.error()) + curve.error.clone();
    if movement.is_zero() {
        return Rational::zero();
    }
    // The inverse written ellipse scales by at most 1 / written_minor.
    // `aspect` bounds exact_major / written_minor and written_major /
    // written_minor, so both endpoint order and endpoint displacement use
    // the same certificate. Without separation, cover the whole carrier.
    let separated = (0..3).any(|i| {
        (&start.point.xyz[i].value - &end.point.xyz[i].value).abs()
            > &start.point.xyz[i].error
                + &end.point.xyz[i].error
                + &movement * &curve.aspect * Rational::from_i64(4)
    });
    if separated {
        &curve.error + &(&movement * &curve.aspect * Rational::from_i64(4))
    } else {
        &curve.error + &curve.diameter
    }
}
