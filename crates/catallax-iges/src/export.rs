use crate::{
    IgesAppearance, IgesError, IgesOptions, IgesReport, exact as ex,
    format::{Graph, Heading, Value, lengths, text},
};
use catallax_numbers::{Ball, Decider, Integer, Outcome, Rational, Real, Refusal, Sign};
use catallax_shapes::{
    BSplineCurve, BSplineSurface, ChartedSurface, Circle, Curve, Point3, SplineSupport, Surface,
    SurfaceId, Vector3, restricted_controls,
};
use catallax_topology::{
    BodyId, BodyKind, EdgeId, FaceId, FaceStyle, Loop, Model, Sense, ShellId, VertexId,
};
use std::collections::{BTreeMap, BTreeSet};

#[path = "fit.rs"]
mod fit;
#[path = "measured.rs"]
mod measured;
#[path = "round.rs"]
mod round;
#[path = "unroll.rs"]
mod unroll;

use measured::Chart;

struct Exporter<'a> {
    model: &'a Model,
    dec: &'a mut Decider,
    graph: Graph,
    vertices: BTreeMap<VertexId, usize>,
    /// The vertex that is written for each corner that another corner of a face is on.
    shared: BTreeMap<VertexId, VertexId>,
    points: Vec<[Rational; 3]>,
    edges: BTreeMap<EdgeId, (usize, bool)>,
    edge_rows: Vec<Value>,
    surfaces: BTreeMap<SurfaceId, usize>,
    /// Where a ring edge takes its vertex, when a seam has to reach it.
    starts: BTreeMap<EdgeId, Point3>,
    /// The two written rows of an arc cut in two where a seam lands on it, in
    /// the curve's own direction.
    cut: BTreeMap<EdgeId, [usize; 2]>,
    /// The vertex of an arc that is about to be cut.
    cut_points: BTreeMap<EdgeId, [Rational; 3]>,
    /// Edges between two faces on cylinders or cones, which are not cut.
    between: BTreeSet<EdgeId>,
    vertex_list: usize,
    edge_list: usize,
    bound: Rational,
    trim_error: Rational,
    parameter_error: Rational,
    /// The largest rounding of a coordinate or a radius.
    rounding: Rational,
    /// The largest rounding of a unit direction's component.
    turning: Rational,
    /// The farthest a surface's own origin lies from the file's.
    reach: Rational,
    /// The largest change of a written cone's slope from its exact one.
    surface_error: Rational,
    /// Tolerance for each traced curve fit.
    fit_tolerance: Rational,
    added: usize,
    seams: usize,
    faces: usize,
    styles: &'a BTreeMap<FaceId, FaceStyle>,
    /// Edges with a tolerance whose bodies carry no paths on their faces. They
    /// are written as exact edges are, with their curves alone.
    pathless: BTreeSet<EdgeId>,
}

pub(crate) fn prepare(
    model: &Model,
    bodies: &[BodyId],
    options: &IgesOptions,
    appearance: &IgesAppearance,
    dec: &mut Decider,
) -> Result<(String, IgesReport), IgesError> {
    let mut seen = BTreeSet::new();
    let mut pathless = BTreeSet::new();
    for body in bodies {
        if !seen.insert(*body) {
            return Err(IgesError::InvalidTopology("duplicate body".into()));
        }
        if !model.body(*body).marks.is_empty() {
            return Err(IgesError::UncertifiedModel);
        }
        // A body opened from a file within tolerances carries no paths until
        // one is asked of it. It is written as STEP writes it, without them,
        // and the file states its widest tolerance.
        let faults = model.check(*body);
        if faults.iter().any(|f| f.code != "topology.missing-trace") {
            return Err(IgesError::InvalidTopology(format!("{faults:?}")));
        }
        if !faults.is_empty() {
            pathless.extend(model.edges_of_body(*body));
        }
        // Validate kinds before attempting numeric conversion.
        for f in model.faces_of_body(*body) {
            let surface = model.geom().surface(model.face(f).surface);
            if !matches!(
                surface,
                Surface::Plane(_)
                    | Surface::Cylinder(_)
                    | Surface::Cone(_)
                    | Surface::Sphere(_)
                    | Surface::Torus(_)
                    | Surface::BSpline(
                        SplineSupport::RationalPatch(_)
                            | SplineSupport::BezierExtrusion(_)
                            | SplineSupport::RationalAtlas(_)
                    )
                    | Surface::Charted(ChartedSurface::Spline(_))
            ) {
                return Err(on_face(
                    model,
                    f,
                    IgesError::UnsupportedSurface(surface.kind()),
                ));
            }
        }
        let unwritten = |edge: EdgeId| {
            let curve = model.geom().curve(model.edge(edge).curve);
            (!matches!(
                curve,
                Curve::Line(_)
                    | Curve::Circle(_)
                    | Curve::BSpline(_)
                    | Curve::Ellipse(_)
                    | Curve::Intersection(_)
            ))
            .then(|| IgesError::UnsupportedCurve(curve.kind()))
        };
        for f in model.faces_of_body(*body) {
            for lp in &model.face(f).loops {
                let Loop::Coedges(coedges) = model.loop_(*lp) else {
                    continue;
                };
                for coedge in coedges {
                    if let Some(error) = unwritten(model.coedge(*coedge).edge) {
                        return Err(on_face(model, f, error));
                    }
                }
            }
        }
        if let Some(error) = model.edges_of_body(*body).into_iter().find_map(unwritten) {
            return Err(error);
        }
    }
    let mut graph = Graph::default();
    let vertex_list = graph.add(502, 1, vec![]);
    let edge_list = graph.add(504, 1, vec![]);
    let mut e = Exporter {
        model,
        dec,
        graph,
        vertex_list,
        edge_list,
        vertices: BTreeMap::new(),
        shared: BTreeMap::new(),
        points: vec![],
        edges: BTreeMap::new(),
        edge_rows: vec![],
        surfaces: BTreeMap::new(),
        starts: BTreeMap::new(),
        cut: BTreeMap::new(),
        cut_points: BTreeMap::new(),
        between: BTreeSet::new(),
        bound: Rational::zero(),
        trim_error: Rational::zero(),
        parameter_error: Rational::zero(),
        rounding: Rational::zero(),
        turning: Rational::zero(),
        reach: Rational::zero(),
        surface_error: Rational::zero(),
        fit_tolerance: options.tolerance.clone().mul_pow2(-2),
        added: 0,
        seams: 0,
        faces: 0,
        styles: &appearance.faces,
        pathless,
    };
    let mut solids = 0;
    let mut surface_shells = 0;
    for body in bodies {
        match model.body(*body).kind {
            BodyKind::Empty => continue,
            BodyKind::Solid => {}
            BodyKind::Surface => {
                // A sheet is a shell outside any solid: form 2 when it has a
                // boundary, form 1 when every edge is used twice.
                for lump in &model.body(*body).lumps {
                    for shell in &model.lump(*lump).shells {
                        let id = e.shell(*shell)?;
                        e.graph.entities[(id - 1) / 2].root = true;
                        e.graph.name(id, appearance.bodies.get(body))?;
                        surface_shells += 1;
                    }
                }
                continue;
            }
            _ => return Err(IgesError::InvalidTopology("not a solid".into())),
        }
        for lump in &model.body(*body).lumps {
            let shells = &model.lump(*lump).shells;
            let outer = e.shell(shells[0])?;
            let mut values = vec![outer.into(), 1usize.into(), (shells.len() - 1).into()];
            for shell in &shells[1..] {
                values.push(e.shell(*shell)?.into());
                values.push(1usize.into());
            }
            let id = e.graph.add(186, 0, values);
            e.graph.entities[(id - 1) / 2].root = true;
            e.graph.name(id, appearance.bodies.get(body))?;
            solids += 1;
        }
    }
    let mut vertices = vec![e.points.len().into()];
    for p in &e.points {
        vertices.extend(lengths(p.clone()));
    }
    e.graph.entities[(vertex_list - 1) / 2].values = vertices;
    let edge_count = e.edge_rows.len() / 5;
    let mut edges = vec![edge_count.into()];
    edges.append(&mut e.edge_rows);
    e.graph.entities[(edge_list - 1) / 2].values = edges;
    // All metric parameters share one rational scale. Their denominators divide D,
    // so every q * D * decimal(1/D) is an exactly representable finite decimal.
    let denominator = ex::denominator(e.graph.lengths().map(|q| q / options.units.millimetres()));
    // Tens only move the point. The rest of a denominator longer than a readable
    // number leaves no scaled value readable, so no scale would help.
    let longest = Integer::from_i64(10).pow(ex::READABLE).bit_length();
    // Numbers of a measured body are binary64, and are written as they are.
    let known = known_to(model, bodies);
    let scale = if known.is_some() || ex::without_tens(&denominator).bit_length() > longest {
        Rational::one()
    } else {
        ex::scale(denominator, options.scale_digits)?
    };
    let resolution = known.clone().unwrap_or_else(least);
    let (file, written) = e.graph.file(
        &Heading {
            start: match known {
                None => "Catallax exact-surface B-rep",
                Some(_) => "Catallax B-rep of a tolerant body; deviation not established",
            },
            resolution: real(&resolution.to_decimal_bounds(17).1),
        },
        &scale,
        options.units,
    )?;
    // A length's last rounding moves the file, not the definition it was scaled
    // from, and moves an entity as far as any other rounding does.
    let written = &(&Rational::from_i64(ROUNDINGS) * &written) / &scale;
    let surface_error = &e.surface_error * &(&e.bound + &e.reach);
    let trim_deviation =
        &(&(&(&e.trim_error + &e.parameter_error) + &e.rounded()) + &written) + &surface_error;
    let deviation = &(&(&scale - &Rational::one()).abs() * &e.bound) + &(&scale * &trim_deviation);
    if known.is_none() && deviation > options.tolerance {
        return Err(IgesError::ToleranceExceeded {
            proven: Box::new(deviation),
            requested: Box::new(options.tolerance.clone()),
        });
    }
    let proven = |bound| known.is_none().then_some(bound);
    let report = IgesReport {
        max_deviation: proven(deviation),
        trim_deviation: proven(trim_deviation),
        resolution,
        scale,
        coordinate_bound: e.bound,
        units: options.units,
        solids,
        surface_shells,
        faces: e.faces,
        edges: edge_count,
        added_edges: e.seams,
        vertices: e.points.len(),
        added_vertices: e.added,
    };
    Ok((file, report))
}

/// The finest resolution a file states. No reader keeps a finer one.
fn least() -> Rational {
    Rational::from_ratio(1, 1_000_000_000).expect("nonzero denominator")
}

/// The widest tolerance in the bodies, or none where all of them are exact.
fn known_to(model: &Model, bodies: &[BodyId]) -> Option<Rational> {
    let mut widest: Option<Rational> = None;
    for &body in bodies {
        let faces = model.faces_of_body(body);
        let edges = model.edges_of_body(body);
        let vertices = model.vertices_of_body(body);
        let all = (faces.iter().map(|f| &model.face(*f).tolerance))
            .chain(edges.iter().map(|e| &model.edge(*e).tolerance))
            .chain(vertices.iter().map(|v| &model.vertex(*v).tolerance));
        for tolerance in all.flatten() {
            widest = Some(widest.unwrap_or_else(least).max(tolerance.mm().clone()));
        }
    }
    widest
}

/// A decimal as an IGES real, which has a point.
fn real(decimal: &str) -> String {
    let (digits, power) = match decimal.split_once('e') {
        Some((digits, power)) => (digits, format!("E{power}")),
        None => (decimal, String::new()),
    };
    let point = if digits.contains('.') { "" } else { ".0" };
    format!("{digits}{point}{power}")
}

/// A finite-decimal cone semi-angle in degrees, close to `atan(slope)`, and
/// an upper bound on the slope's difference from the exact `slope`.
fn cone_angle(slope: &Real, dec: &mut Decider) -> Result<(Rational, Rational), IgesError> {
    const BITS: u32 = 192;
    let pi = Ball::pi_checked(BITS, dec)?;
    let angle = dec.enclose_at(slope, BITS)?.atan_checked(dec)?;
    let degrees = angle
        * Ball::from_rational(&Rational::from_i64(180), BITS)
        * Ball::from_rational(&Rational::from_i64(1), BITS);
    let degrees = degrees
        .checked_div(&pi)
        .ok_or(IgesError::UnrepresentableDefinition("cone angle radians"))?;
    let (lower, upper) = degrees.mid().to_decimal_bounds(25);
    let exact = dec.enclose_at(slope, BITS)?;
    let mut best: Option<(Rational, Rational)> = None;
    for text in [&lower, &upper] {
        let q = Rational::parse(text)
            .map_err(|_| IgesError::UnrepresentableDefinition("cone angle decimal"))?;
        if q.sign() != Sign::Positive || q >= Rational::from_i64(90) {
            continue;
        }
        let radians = Ball::from_rational(&q, BITS)
            * pi.clone()
            * Ball::from_rational(&Rational::from_ratio(1, 180).expect("nonzero"), BITS);
        let Some(tan) = radians.sin().checked_div(&radians.cos()) else {
            continue;
        };
        let delta = &tan - &exact;
        let error = delta.lo().abs().max(delta.hi().abs());
        if best.as_ref().is_none_or(|(_, previous)| error < *previous) {
            best = Some((q, error));
        }
    }
    best.ok_or(IgesError::UnrepresentableDefinition(
        "cone semi-angle rounds outside (0, 90) degrees",
    ))
}

/// Names the face a definition cannot be written for, in the detail of a
/// refusal with the failure's own code. Other failures are not about one face.
fn on_face(model: &Model, face: FaceId, error: IgesError) -> IgesError {
    let (code, detail) = match error {
        IgesError::UnsupportedSurface(kind) => (
            "iges.unsupported-surface",
            format!("surface kind {kind:?} is not written"),
        ),
        IgesError::UnsupportedCurve(kind) => (
            "iges.unsupported-curve",
            format!("curve kind {kind:?} is not written"),
        ),
        IgesError::UnrepresentableDefinition(detail) => {
            ("iges.unrepresentable-definition", detail.to_owned())
        }
        error => return error,
    };
    let made = model
        .face_origins(face)
        .first()
        .map_or_else(String::new, |origin| {
            format!(" ({} of `{}`)", origin.role.name(), origin.step)
        });
    IgesError::Decision(Refusal::new(
        code,
        format!("face {}{made}: {detail}", face.index()),
    ))
}

/// How many roundings of a coordinate or a direction bound what they move; see
/// [`Exporter::rounded`].
const ROUNDINGS: i64 = 100;

/// How far a rounded point may lie off the definition it was rounded from, for
/// each millimetre of the part's reach. Numbers are rounded to a count of digits,
/// so what is left grows with them. A larger gap is no rounding, and refuses.
fn snap() -> Rational {
    Rational::from_ratio(1, 1_000_000_000_000_000_000).expect("nonzero denominator")
}

impl Exporter<'_> {
    /// The bound on what rounding moves, over every written entity.
    ///
    /// Let `d` bound each coordinate's and radius's rounding and `t` each
    /// component's of a unit direction. A vertex, a line and a spline move by
    /// at most `3d`. A circle's first axis is the way from its rounded centre
    /// to its rounded start, so it turns by at most `7d / r + 3t`, its normal by
    /// `3t` and its second axis by both. With its centre and radius the circle
    /// moves by at most `18d + 12 t r`, and its end slides along it by no more
    /// than three times that. A plane or a cylinder moves by at most
    /// `4d + 12 t l` at a distance `l` from its own origin. Every point of the
    /// boundary is within `bound + reach` of that origin, which `r` also is.
    /// A face lies between its surface and its edges, so the two are added.
    fn rounded(&self) -> Rational {
        let far = &self.bound + &self.reach;
        &Rational::from_i64(ROUNDINGS) * &(&self.rounding + &(&self.turning * &far))
    }
    fn number(&mut self, x: &Real) -> Result<Rational, IgesError> {
        let (value, error) = ex::number(x, self.dec)?;
        self.rounding = self.rounding.clone().max(error);
        Ok(value)
    }
    fn position(&mut self, p: &Point3) -> Result<[Rational; 3], IgesError> {
        Ok([self.number(&p.x)?, self.number(&p.y)?, self.number(&p.z)?])
    }
    /// A surface's own origin.
    fn origin(&mut self, p: &Point3) -> Result<[Rational; 3], IgesError> {
        let p = self.position(p)?;
        self.reach = self.reach.clone().max(ex::bound(&p));
        Ok(p)
    }
    fn unit(&mut self, v: &Vector3) -> Result<[Rational; 3], IgesError> {
        let v = v.scaled(&(Real::one() / v.norm_squared().sqrt()));
        let mut unit = [Rational::zero(), Rational::zero(), Rational::zero()];
        for (out, value) in unit.iter_mut().zip([&v.x, &v.y, &v.z]) {
            let (value, error) = ex::number(value, self.dec)?;
            self.turning = self.turning.clone().max(error);
            *out = value;
        }
        Ok(unit)
    }
    /// A unit direction's component, rounded to a readable decimal.
    fn component(&mut self, value: &Rational) -> Result<Rational, IgesError> {
        let (value, error) = ex::terminating(value)?;
        self.turning = self.turning.clone().max(error);
        Ok(value)
    }
    /// A length computed from rounded values, itself rounded to a finite
    /// decimal. One computed from exact values stays as it is.
    fn shortened(&mut self, length: Rational) -> Result<Rational, IgesError> {
        if self.rounding.is_zero() && self.turning.is_zero() {
            return Ok(length);
        }
        let (length, error) = ex::terminating(&length)?;
        self.rounding = self.rounding.clone().max(error);
        Ok(length)
    }
    /// The largest gap that rounding explains in this part.
    fn slack(&self) -> Rational {
        &snap() * &(&(&self.bound + &self.reach) + &Rational::one())
    }
    /// Admits a residual that rounding leaves, and adds it to the bound.
    fn settles(&mut self, residual: Rational) -> bool {
        let residual = residual.abs();
        if residual.is_zero() {
            return true;
        }
        if residual > self.slack() {
            return false;
        }
        self.trim_error = self.trim_error.clone().max(residual);
        true
    }
    /// Admits a residual that a file's binary64 numbers leave, as when a part
    /// read from one is saved, and adds it to the bound.
    fn read_from(&mut self, residual: Rational) -> bool {
        let residual = residual.abs();
        let binary = Rational::from_ratio(1, 1_000_000_000_000).expect("nonzero denominator");
        if residual > &binary * &(&(&self.bound + &self.reach) + &Rational::one()) {
            return self.settles(residual);
        }
        self.trim_error = self.trim_error.clone().max(residual);
        true
    }
    fn include(&mut self, p: &[Rational; 3]) {
        self.bound = self.bound.clone().max(ex::bound(p));
    }
    fn add_vertex(&mut self, p: [Rational; 3]) -> usize {
        self.include(&p);
        self.points.push(p);
        self.points.len()
    }
    fn vertex(&mut self, v: VertexId) -> Result<usize, IgesError> {
        if let Some(i) = self.vertices.get(&v) {
            return Ok(*i);
        }
        let index = match self.shared.get(&v) {
            Some(&other) => self.vertex(other)?,
            None => {
                let p = self.written_place(v)?;
                self.add_vertex(p)
            }
        };
        self.vertices.insert(v, index);
        Ok(index)
    }
    fn written_place(&mut self, v: VertexId) -> Result<[Rational; 3], IgesError> {
        self.position(&self.model.geom().position(self.model.vertex(v).point))
    }
    fn point(&mut self, p: &Point3) -> Result<usize, IgesError> {
        let p = self.origin(p)?;
        let mut values = lengths(p);
        values.push(0usize.into());
        Ok(self.graph.add(116, 0, values))
    }
    fn direction(&mut self, v: &Vector3) -> Result<usize, IgesError> {
        let v = match ex::vector(v, self.dec) {
            Err(IgesError::UnrepresentableDefinition(_)) => self.unit(v)?,
            exact => exact?,
        };
        let mut v = ex::integer_vector(v);
        if ex::dot(&v, &v).is_zero() {
            return Err(IgesError::UnrepresentableDefinition("zero direction"));
        }
        // Only the ratio counts. A reader takes a number without a point for a
        // machine integer, so a long one is moved below ten, by a power of ten.
        let largest = v
            .iter()
            .map(Rational::abs)
            .fold(Rational::zero(), Rational::max);
        let mut unit = Rational::one();
        while (&unit * &Rational::from_i64(1_000_000_000)) < largest {
            unit = &unit * &Rational::from_i64(10);
        }
        if unit != Rational::one() {
            while (&unit * &Rational::from_i64(10)) <= largest {
                unit = &unit * &Rational::from_i64(10);
            }
            for value in &mut v {
                let (rounded, error) = ex::terminating(&(&*value / &unit))?;
                self.turning = self.turning.clone().max(error);
                *value = rounded;
            }
        }
        let values = v
            .iter()
            .map(ex::decimal)
            .collect::<Result<Vec<_>, _>>()?
            .into_iter()
            .map(text)
            .collect();
        Ok(self.graph.add(123, 0, values))
    }
    fn surface(&mut self, id: SurfaceId) -> Result<usize, IgesError> {
        if let Some(i) = self.surfaces.get(&id) {
            return Ok(*i);
        }
        let entity = match self.model.geom().surface(id).clone() {
            Surface::Plane(s) => {
                let p = self.point(&s.origin)?;
                let n = self.direction(&s.normal)?;
                let x = self.direction(&s.ref_dir)?;
                self.graph.add(190, 1, vec![p.into(), n.into(), x.into()])
            }
            Surface::Cylinder(s) => {
                let p = self.point(&s.origin)?;
                let n = self.direction(&s.axis)?;
                let r = self.number(&s.radius())?;
                let x = self.direction(&s.ref_dir)?;
                self.graph
                    .add(192, 1, vec![p.into(), n.into(), Value::Length(r), x.into()])
            }
            Surface::Cone(s) => {
                let p = self.point(&s.apex)?;
                let n = self.direction(&s.axis)?;
                let angle = if matches!(
                    self.dec.compare(&s.slope, &Real::one()),
                    Outcome::ProvenCoincident(_)
                ) {
                    Rational::from_i64(45)
                } else {
                    let (angle, error) = cone_angle(&s.slope, self.dec)?;
                    self.surface_error = self.surface_error.clone().max(error);
                    angle
                };
                {
                    let x = self.direction(&s.ref_dir)?;
                    self.graph.add(
                        194,
                        1,
                        vec![
                            p.into(),
                            n.into(),
                            Value::Length(Rational::zero()),
                            text(ex::decimal(&angle)?),
                            x.into(),
                        ],
                    )
                }
            }
            Surface::Sphere(s) => {
                let center = self.point(&s.center)?;
                let axis = self.direction(&s.axis)?;
                let reference = self.direction(&s.ref_dir)?;
                let radius = self.number(&s.radius)?;
                self.graph.add(
                    196,
                    1,
                    vec![
                        center.into(),
                        Value::Length(radius),
                        axis.into(),
                        reference.into(),
                    ],
                )
            }
            Surface::Torus(s) => {
                let center = self.point(&s.center)?;
                let axis = self.direction(&s.axis)?;
                let reference = self.direction(&s.ref_dir)?;
                let major = self.number(&s.major)?;
                let minor = self.number(&s.minor)?;
                self.graph.add(
                    198,
                    1,
                    vec![
                        center.into(),
                        axis.into(),
                        Value::Length(major),
                        Value::Length(minor),
                        reference.into(),
                    ],
                )
            }
            Surface::BSpline(SplineSupport::RationalPatch(patch)) => {
                let g = patch.carrier();
                let [[u0, u1], [v0, v1]] = g.domain();
                let [[d0, d1], [e0, e1]] = patch.domain();
                if [u0, u1, v0, v1] != [d0, d1, e0, e1] {
                    return Err(IgesError::UnrepresentableDefinition(
                        "a rational patch narrower than its carrier",
                    ));
                }
                self.spline_surface(g, [false, false])?
            }
            Surface::BSpline(SplineSupport::BezierExtrusion(wall)) => {
                self.spline_surface(wall.carrier(), [false, false])?
            }
            Surface::BSpline(SplineSupport::RationalAtlas(atlas)) if atlas.covers_source() => {
                let closed = [atlas.periodic_u(), atlas.periodic_v()];
                self.spline_surface(atlas.source(), closed)?
            }
            Surface::Charted(ChartedSurface::Spline(patch)) => {
                self.spline_surface(&patch, [false, false])?
            }
            s => return Err(IgesError::UnsupportedSurface(s.kind())),
        };
        self.surfaces.insert(id, entity);
        Ok(entity)
    }
    /// A whole B-spline surface, with its own knots, weights and controls.
    fn spline_surface(
        &mut self,
        g: &BSplineSurface,
        closed: [bool; 2],
    ) -> Result<usize, IgesError> {
        let [nu, nv] = g.control_count();
        let [du, dv] = g.degrees();
        let weights = g
            .weights()
            .iter()
            .map(|w| ex::rational(w, self.dec))
            .collect::<Result<Vec<_>, _>>()?;
        let polynomial = weights.iter().all(|w| *w == weights[0]);
        let mut values = vec![
            text(nu - 1),
            text(nv - 1),
            text(du),
            text(dv),
            text(usize::from(closed[0])),
            text(usize::from(closed[1])),
            text(usize::from(polynomial)),
            text(0),
            text(0),
        ];
        for knot in g.knots().into_iter().flatten() {
            values.push(text(ex::decimal(knot)?));
        }
        // IGES lists weights and controls with the first index fastest.
        for v in 0..nv {
            for u in 0..nu {
                values.push(text(ex::decimal(&weights[u * nv + v])?));
            }
        }
        for v in 0..nv {
            for u in 0..nu {
                // Positive weights keep the patch in its control hull.
                let p = self.position(&g.controls()[u * nv + v])?;
                self.include(&p);
                values.extend(lengths(p));
            }
        }
        for end in g.domain().into_iter().flatten() {
            values.push(text(ex::decimal(end)?));
        }
        Ok(self.graph.add(128, 0, values))
    }
    /// The part of a polynomial span between two vertices, from the first to
    /// the second. The vertices' parameters are rounded, and the end controls
    /// are the vertices themselves. The span's speed bounds the first and the
    /// ends' gaps bound the second.
    fn trimmed_span(
        &mut self,
        c: &BSplineCurve,
        ends: [VertexId; 2],
        [a, b]: [usize; 2],
    ) -> Result<usize, IgesError> {
        let refused = || IgesError::UnrepresentableDefinition("a trimmed curve of several spans");
        let degree = c.degree();
        let one = Rational::one();
        if c.control_count() != degree + 1 || !c.weights().all(|w| w.rational_ref() == Some(&one)) {
            return Err(refused());
        }
        let [low, high] = c.domain().map(Rational::clone);
        let width = &high - &low;
        let mut at = Vec::with_capacity(2);
        let mut slip = Rational::zero();
        for vertex in ends {
            let point = self.model.geom().position(self.model.vertex(vertex).point);
            let value = c
                .parameter_on(&point, self.dec)?
                .ok_or(IgesError::UnrepresentableDefinition(
                    "a spline edge's vertex is not on its curve",
                ))?
                .value()
                .clone();
            let (value, error) = ex::number(&value, self.dec)?;
            slip = slip.max(&error / &width);
            at.push(
                (&(&value - &low) / &width)
                    .max(Rational::zero())
                    .min(one.clone()),
            );
        }
        let mut controls = Vec::with_capacity(degree + 1);
        for control in c.controls() {
            controls.push(self.position(control)?);
        }
        let speed = (0..degree)
            .map(|i| ex::bound(&ex::sub(&controls[i + 1], &controls[i])))
            .fold(Rational::zero(), Rational::max)
            * Rational::from_i64(degree as i64);
        let mut part = restricted_controls(&controls, &at[0], &at[1]);
        let mut moved = Rational::zero();
        for (index, control) in part.iter_mut().enumerate() {
            let written = if index == 0 {
                self.points[a - 1].clone()
            } else if index == degree {
                self.points[b - 1].clone()
            } else {
                let mut written = control.clone();
                for value in &mut written {
                    *value = ex::terminating(value)?.0;
                }
                written
            };
            moved = moved.max(ex::bound(&ex::sub(control, &written)));
            *control = written;
        }
        if moved > self.slack() {
            return Err(IgesError::UnrepresentableDefinition(
                "a spline edge does not end at its vertices",
            ));
        }
        self.trim_error = self
            .trim_error
            .clone()
            .max(&(&speed * &(&slip * &Rational::from_i64(2))) + &moved);
        let mut values = vec![
            text(degree),
            text(degree),
            text(0),
            text(0),
            text(1),
            text(0),
        ];
        for knot in 0..2 {
            values.extend((0..=degree).map(|_| text(knot)));
        }
        values.extend((0..=degree).map(|_| text(1)));
        for control in part {
            self.include(&control);
            values.extend(lengths(control));
        }
        values.extend([text(0), text(1), text(0), text(0), text(0)]);
        Ok(self.graph.add(126, 0, values))
    }
    fn edge(&mut self, id: EdgeId) -> Result<(usize, bool), IgesError> {
        if let Some(x) = self.edges.get(&id) {
            return Ok(*x);
        }
        let edge = self.model.edge(id).clone();
        let curve = self.model.geom().curve(edge.curve).clone();
        let measured = edge.tolerance.is_some() && !self.pathless.contains(&id);
        let fitted = if matches!(curve, Curve::Ellipse(_) | Curve::Intersection(_)) && !measured {
            let (from, to) = if edge.sense == Sense::Same {
                (edge.start, edge.end)
            } else {
                (edge.end, edge.start)
            };
            let from = from.map(|v| self.model.vertex(v).point);
            let to = to.map(|v| self.model.vertex(v).point);
            let trace =
                catallax_intersect::trace(self.model.geom(), edge.curve, from, to, self.dec)
                    .map_err(IgesError::from)?
                    .value;
            Some(fit::fit_trace(&trace, &self.fit_tolerance, self.dec)?)
        } else {
            None
        };
        let (a, b) = match (edge.start, edge.end) {
            (Some(a), Some(b)) => (self.vertex(a)?, self.vertex(b)?),
            (None, None) if fitted.is_some() => {
                let p = fitted.as_ref().expect("fitted curve").points[0].clone();
                let i = self.add_vertex(p);
                self.added += 1;
                (i, i)
            }
            (None, None) if measured => {
                let p = self.measured_start(id)?;
                let i = self.add_vertex(p);
                self.added += 1;
                (i, i)
            }
            (None, None) => {
                let Curve::Circle(ref c) = curve else {
                    return Err(IgesError::UnrepresentableDefinition("unbounded line trim"));
                };
                let start = match self.starts.get(&id) {
                    Some(point) => point.clone(),
                    None => Curve::Circle(c.clone()).parameter_origin(self.model.geom()),
                };
                let p = self.position(&start)?;
                let i = self.add_vertex(p);
                self.added += 1;
                (i, i)
            }
            _ => return Err(IgesError::InvalidTopology("one-ended edge".into())),
        };
        let fitted = fitted.map(|mut fitted| {
            let mut error = fitted.error.clone();
            if edge.start.is_some() {
                let (start, end) = if edge.sense == Sense::Same {
                    (a, b)
                } else {
                    (b, a)
                };
                for (control, vertex) in [(0, start), (fitted.points.len() - 1, end)] {
                    let wanted = self.points[vertex - 1].clone();
                    for i in 0..3 {
                        error = error + (&fitted.points[control][i] - &wanted[i]).abs();
                    }
                    fitted.points[control] = wanted;
                }
            } else {
                let first = fitted.points[0].clone();
                let last = fitted.points.len() - 1;
                for i in 0..3 {
                    error = error + (&fitted.points[last][i] - &first[i]).abs();
                }
                fitted.points[last] = first;
            }
            fitted.error = error;
            fitted
        });
        let (curve, same) = if let Some(fitted) = fitted {
            self.trim_error = self.trim_error.clone().max(fitted.error.clone());
            (self.fit_curve(&fitted, a == b)?, edge.sense == Sense::Same)
        } else {
            match curve {
                _ if measured => (self.measured_curve(id, a == b)?, edge.sense == Sense::Same),
                Curve::Line(_) => {
                    if a == b {
                        return Err(IgesError::UnrepresentableDefinition("collapsed line"));
                    }
                    let mut values = lengths(self.points[a - 1].clone());
                    values.extend(lengths(self.points[b - 1].clone()));
                    (self.graph.add(110, 0, values), true)
                }
                Curve::Circle(c) => (
                    self.circle(&c, a, b, edge.sense == Sense::Same)?,
                    edge.sense == Sense::Same,
                ),
                Curve::BSpline(c) if self.trims(&c, &edge, a, b)? => {
                    let ends = [edge.start, edge.end].map(|v| v.expect("a trimmed edge has ends"));
                    (self.trimmed_span(&c, ends, [a, b])?, true)
                }
                Curve::BSpline(c) => {
                    let whole = c.domain().map(Rational::clone);
                    (
                        self.spline_curve(&c, &whole, false)?,
                        edge.sense == Sense::Same,
                    )
                }
                c => return Err(IgesError::UnsupportedCurve(c.kind())),
            }
        };
        // IGES EdgeList follows the geometric curve, not the Catallax edge sense.
        let (start, end) = if same { (a, b) } else { (b, a) };
        let index = self.edge_rows.len() / 5 + 1;
        self.edge_rows.extend([
            curve.into(),
            self.vertex_list.into(),
            start.into(),
            self.vertex_list.into(),
            end.into(),
        ]);
        self.edges.insert(id, (index, same));
        Ok((index, same))
    }
    /// A fitted traced curve as one degree-seven B-spline.
    fn fit_curve(&mut self, fit: &fit::Fit, closed: bool) -> Result<usize, IgesError> {
        let count = fit.points.len();
        let mut values = vec![
            text(count - 1),
            text(fit.degree),
            text(0),
            text(usize::from(closed)),
            text(1),
            text(0),
        ];
        for knot in &fit.knots {
            values.push(text(ex::decimal(knot)?));
        }
        let one = ex::decimal(&Rational::one())?;
        for _ in 0..count {
            values.push(text(one.clone()));
        }
        for point in &fit.points {
            self.include(point);
            values.extend(lengths(point.clone()));
        }
        let end = fit
            .knots
            .last()
            .cloned()
            .unwrap_or_else(|| Rational::from_i64((count - 1) as i64));
        values.push(text(ex::decimal(&Rational::zero())?));
        values.push(text(ex::decimal(&end)?));
        values.extend([text(0), text(0), text(0)]);
        Ok(self.graph.add(126, 0, values))
    }
    /// A B-spline curve with its own knots, weights and controls, over a part of it.
    fn spline_curve(
        &mut self,
        c: &BSplineCurve,
        range: &[Rational; 2],
        closed: bool,
    ) -> Result<usize, IgesError> {
        let weights = c
            .weights()
            .map(|w| ex::rational(w, self.dec))
            .collect::<Result<Vec<_>, _>>()?;
        let polynomial = weights.iter().all(|w| *w == weights[0]);
        let mut values = vec![
            text(c.control_count() - 1),
            text(c.degree()),
            text(0),
            text(usize::from(closed)),
            text(usize::from(polynomial)),
            text(0),
        ];
        for knot in c.knots() {
            values.push(text(ex::decimal(knot)?));
        }
        for w in &weights {
            values.push(text(ex::decimal(w)?));
        }
        for control in c.controls() {
            // Positive weights keep the curve in its control hull.
            let p = self.position(control)?;
            self.include(&p);
            values.extend(lengths(p));
        }
        for end in range {
            values.push(text(ex::decimal(end)?));
        }
        values.extend([text(0), text(0), text(0)]);
        Ok(self.graph.add(126, 0, values))
    }
    /// Whether an edge covers only part of its spline.
    fn trims(
        &mut self,
        c: &BSplineCurve,
        edge: &catallax_topology::Edge,
        a: usize,
        b: usize,
    ) -> Result<bool, IgesError> {
        if edge.start.is_none() {
            return Ok(false);
        }
        let ends = [c.control(0), c.control(c.control_count() - 1)];
        let (a, b) = if edge.sense == Sense::Same {
            (a, b)
        } else {
            (b, a)
        };
        for (end, vertex) in ends.into_iter().zip([a, b]) {
            let end = self.position(end)?;
            let gap = ex::bound(&ex::sub(&end, &self.points[vertex - 1]));
            if !self.settles(gap) {
                return Ok(true);
            }
        }
        Ok(false)
    }
    fn circle(&mut self, c: &Circle, a: usize, b: usize, same: bool) -> Result<usize, IgesError> {
        let center = self.position(&c.center)?;
        let mut z = self.unit(&c.normal)?;
        let radius = self.number(&c.radius_sq.sqrt())?;
        if radius <= Rational::zero() {
            return Err(IgesError::UnrepresentableDefinition(
                "nonpositive circle radius",
            ));
        }
        // A type-100 arc's native range starts at its local start angle. Give
        // every arc a zero start, at its own first vertex, so [0,T] pcurves
        // have the same range whatever reference ray the circle keeps.
        let start = if same { a } else { b };
        let mut x = ex::sub(&self.points[start - 1], &center).map(|v| &v / &radius);
        let off = &(&ex::dot(&x, &x) - &Rational::one()) * &radius;
        let tilt = &ex::dot(&x, &z) * &radius;
        if !self.read_from(off) || !self.read_from(tilt) {
            return Err(IgesError::UnrepresentableDefinition(
                "arc start is not on its circle",
            ));
        }
        // A direction with no readable decimal is rounded to one.
        for value in x.iter_mut().chain(&mut z) {
            *value = self.component(value)?;
        }
        let mut y = ex::cross(&z, &x);
        for value in &mut y {
            *value = self.component(value)?;
        }
        self.bound = self
            .bound
            .clone()
            .max(ex::bound(&center) + &Rational::from_i64(3) * &radius);
        // Keep the matrix orthonormal, to its last digits where it is rounded.
        // Some independent readers discard scale on circular-arc placements.
        let mut matrix = Vec::new();
        for i in 0..3 {
            matrix.extend([
                text(ex::decimal(&x[i])?),
                text(ex::decimal(&y[i])?),
                text(ex::decimal(&z[i])?),
                Value::Length(center[i].clone()),
            ]);
        }
        let matrix = self.graph.add(124, 0, matrix);
        let (a, b) = if same { (a, b) } else { (b, a) };
        let mut local = |v: usize| -> Result<[Rational; 2], IgesError> {
            let d = ex::sub(&self.points[v - 1], &center);
            let along = self.shortened(ex::dot(&d, &x))?;
            let across = ex::dot(&d, &y);
            // A start a rounding below the axis would read as a whole turn.
            let across = if along > Rational::zero() && self.settles(across.clone()) {
                Rational::zero()
            } else {
                self.shortened(across)?
            };
            Ok([along, across])
        };
        let from = local(a)?;
        let to = local(b)?;
        let id = self.graph.add(
            100,
            0,
            vec![
                Value::Length(Rational::zero()),
                Value::Length(Rational::zero()),
                Value::Length(Rational::zero()),
                Value::Length(from[0].clone()),
                Value::Length(from[1].clone()),
                Value::Length(to[0].clone()),
                Value::Length(to[1].clone()),
            ],
        );
        self.graph.entities[(id - 1) / 2].transform = matrix;
        Ok(id)
    }
    /// A face's own loops. A chart gives each use its path in the surface's parameters.
    fn loops(
        &mut self,
        f: &catallax_topology::Face,
        chart: Option<&Chart>,
    ) -> Result<Vec<usize>, IgesError> {
        let mut loops = Vec::new();
        for lp in &f.loops {
            let mut values = vec![];
            match self.model.loop_(*lp).clone() {
                Loop::Vertex(v) => {
                    let v = self.vertex(v)?;
                    values.extend([
                        1usize.into(),
                        1usize.into(),
                        self.vertex_list.into(),
                        v.into(),
                        1usize.into(),
                        0usize.into(),
                    ]);
                }
                Loop::Coedges(mut cs) => {
                    if f.sense == Sense::Reversed {
                        cs.reverse();
                    }
                    values.push(0usize.into());
                    let mut uses = 0usize;
                    for id in cs {
                        let c = self.model.coedge(id).clone();
                        let (rows, same) = match self.cut.get(&c.edge) {
                            Some(rows) => {
                                let edge = self.model.edge(c.edge);
                                (rows.to_vec(), edge.sense == Sense::Same)
                            }
                            None => {
                                let (e, same) = self.edge(c.edge)?;
                                (vec![e], same)
                            }
                        };
                        let orient = ((c.sense == Sense::Same) == same) == (f.sense == Sense::Same);
                        let mut rows = rows;
                        if !orient {
                            rows.reverse();
                        }
                        for e in rows {
                            uses += 1;
                            values.extend([
                                0usize.into(),
                                self.edge_list.into(),
                                e.into(),
                                usize::from(orient).into(),
                            ]);
                            values.extend(match chart {
                                Some(chart) => self.path(id, chart, orient)?,
                                None => vec![0usize.into()],
                            });
                        }
                    }
                    values[0] = uses.into();
                }
            }
            loops.push(self.graph.add(508, 1, values));
        }
        Ok(loops)
    }
    /// Writes a face. A definition that cannot be written names it.
    fn face(&mut self, id: FaceId) -> Result<usize, IgesError> {
        self.face_entity(id)
            .map_err(|error| on_face(self.model, id, error))
    }
    fn face_entity(&mut self, id: FaceId) -> Result<usize, IgesError> {
        let f = self.model.face(id).clone();
        let measured = self.is_measured(&f);
        if !measured
            && f.loops.is_empty()
            && matches!(
                self.model.geom().surface(f.surface),
                Surface::Sphere(_) | Surface::Torus(_)
            )
        {
            return self.round_face(&f);
        }
        if f.loops.is_empty() {
            return Err(IgesError::UnrepresentableDefinition("unbounded face"));
        }
        let (s, loops) = if measured {
            let (s, chart) = self.chart(&f)?;
            (s, self.loops(&f, Some(&chart))?)
        } else {
            let axial = matches!(
                self.model.geom().surface(f.surface),
                Surface::Cylinder(_) | Surface::Cone(_)
            );
            let unrolled = if axial { self.unroll(&f)? } else { None };
            let loops = match unrolled {
                Some(wires) => wires,
                None => self.loops(&f, None)?,
            };
            (self.surface(f.surface)?, loops)
        };
        // Catallax boundaries have no distinguished outer loop; IGES permits
        // flag zero. Their orientation selects the finite face and its holes.
        let mut values = vec![s.into(), loops.len().into(), 0usize.into()];
        values.extend(loops.into_iter().map(Value::from));
        self.faces += 1;
        Ok(self.graph.add(510, 1, values))
    }
    fn shell(&mut self, id: ShellId) -> Result<usize, IgesError> {
        let faces = self.model.shell(id).faces.clone();
        let model = self.model;
        let shared = model.touching_corners(&faces, |v| self.written_place(v))?;
        self.shared.extend(shared);
        // The faces on cylinders and cones come first: a seam says where the
        // vertex of a ring it reaches has to be, and where an arc is cut.
        let axial = faces
            .iter()
            .copied()
            .filter(|f| {
                let surface = self.model.geom().surface(self.model.face(*f).surface);
                matches!(surface, Surface::Cylinder(_) | Surface::Cone(_))
            })
            .collect::<Vec<_>>();
        let mut once = BTreeSet::new();
        for &f in &axial {
            for lp in &self.model.face(f).loops {
                if let Loop::Coedges(cs) = self.model.loop_(*lp) {
                    for c in cs {
                        let edge = self.model.coedge(*c).edge;
                        if !once.insert(edge) {
                            self.between.insert(edge);
                        }
                    }
                }
            }
        }
        let mut written = BTreeMap::new();
        for f in axial {
            written.insert(f, self.face(f)?);
        }
        let mut values = vec![faces.len().into()];
        let mut uses: BTreeMap<EdgeId, usize> = BTreeMap::new();
        for f in faces {
            for lp in &self.model.face(f).loops {
                if let Loop::Coedges(cs) = self.model.loop_(*lp) {
                    for c in cs {
                        *uses.entry(self.model.coedge(*c).edge).or_default() += 1;
                    }
                }
            }
            let entity = match written.get(&f) {
                Some(&entity) => entity,
                None => self.face(f)?,
            };
            if let Some(style) = self.styles.get(&f) {
                self.graph.style(entity, style)?;
            }
            values.push(entity.into());
            values.push(usize::from(self.model.face(f).sense == Sense::Same).into());
        }
        let form = if uses.values().all(|n| *n == 2) { 1 } else { 2 };
        Ok(self.graph.add(514, form, values))
    }
}
