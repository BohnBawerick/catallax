use crate::{
    IgesAppearance, IgesError, IgesOptions, IgesReport, exact as ex,
    format::{Graph, Value, lengths, text},
};
use catallax_numbers::{Decider, Integer, Outcome, Rational, Real, Refusal, sin_cos_degrees};
use catallax_shapes::{
    BSplineCurve, BSplineSurface, Circle, Curve, Point3, SplineSupport, Surface, SurfaceId,
    Vector3, restricted_controls,
};
use catallax_topology::{
    BodyId, BodyKind, EdgeId, FaceId, FaceStyle, Loop, Model, Sense, ShellId, VertexId,
};
use std::collections::{BTreeMap, BTreeSet};

#[path = "round.rs"]
mod round;

struct Exporter<'a> {
    model: &'a Model,
    dec: &'a mut Decider,
    graph: Graph,
    vertices: BTreeMap<VertexId, usize>,
    points: Vec<[Rational; 3]>,
    edges: BTreeMap<EdgeId, (usize, bool)>,
    edge_rows: Vec<Value>,
    surfaces: BTreeMap<SurfaceId, usize>,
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
    added: usize,
    seams: usize,
    faces: usize,
    styles: &'a BTreeMap<FaceId, FaceStyle>,
    colours: BTreeMap<[Rational; 3], usize>,
}

pub(crate) fn prepare(
    model: &Model,
    bodies: &[BodyId],
    options: &IgesOptions,
    appearance: &IgesAppearance,
    dec: &mut Decider,
) -> Result<(String, IgesReport), IgesError> {
    let mut seen = BTreeSet::new();
    for body in bodies {
        if !seen.insert(*body) {
            return Err(IgesError::InvalidTopology("duplicate body".into()));
        }
        if !model.body(*body).marks.is_empty() {
            return Err(IgesError::UncertifiedModel);
        }
        let faults = model.check(*body);
        if !faults.is_empty() {
            return Err(IgesError::InvalidTopology(format!("{faults:?}")));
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
                        SplineSupport::RationalPatch(_) | SplineSupport::BezierExtrusion(_)
                    )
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
            (!matches!(curve, Curve::Line(_) | Curve::Circle(_) | Curve::BSpline(_)))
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
        points: vec![],
        edges: BTreeMap::new(),
        edge_rows: vec![],
        surfaces: BTreeMap::new(),
        bound: Rational::zero(),
        trim_error: Rational::zero(),
        parameter_error: Rational::zero(),
        rounding: Rational::zero(),
        turning: Rational::zero(),
        reach: Rational::zero(),
        added: 0,
        seams: 0,
        faces: 0,
        styles: &appearance.faces,
        colours: BTreeMap::new(),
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
                        e.name(id, appearance.bodies.get(body))?;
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
            e.name(id, appearance.bodies.get(body))?;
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
    let scale = if ex::without_tens(&denominator).bit_length() > longest {
        Rational::one()
    } else {
        ex::scale(denominator, options.scale_digits)?
    };
    let (file, written) = e.graph.file(&scale, options.units)?;
    // A length's last rounding moves the file, not the definition it was scaled
    // from, and moves an entity as far as any other rounding does.
    let written = &(&Rational::from_i64(ROUNDINGS) * &written) / &scale;
    let trim_deviation = &(&(&e.trim_error + &e.parameter_error) + &e.rounded()) + &written;
    let deviation = &(&(&scale - &Rational::one()).abs() * &e.bound) + &(&scale * &trim_deviation);
    if deviation > options.tolerance {
        return Err(IgesError::ToleranceExceeded {
            proven: Box::new(deviation),
            requested: Box::new(options.tolerance.clone()),
        });
    }
    let report = IgesReport {
        max_deviation: deviation,
        trim_deviation,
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
        let p = self.position(&self.model.geom().position(self.model.vertex(v).point))?;
        let index = self.add_vertex(p);
        self.vertices.insert(v, index);
        Ok(index)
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
                    if s.slope.as_rational().is_some() {
                        return Err(IgesError::UnrepresentableDefinition(
                            "rational cone slope other than one is not covered",
                        ));
                    }
                    // A candidate degree angle is accepted only after an exact
                    // trigonometric identity proof. No atan enclosure is a proof.
                    let angle = self.dec.enclose_at(&s.slope, 128)?.atan_checked(self.dec)?;
                    let degrees = (angle
                        * catallax_numbers::Ball::from_rational(&Rational::from_i64(180), 128))
                    .checked_div(&catallax_numbers::Ball::pi_checked(128, self.dec)?)
                    .unwrap();
                    let (a, b) = degrees.mid().to_decimal_bounds(3);
                    let mut found = None;
                    for t in [a, b] {
                        let q = Rational::parse(&t).unwrap();
                        let [sin, cos] = sin_cos_degrees(&q, self.dec)?;
                        if matches!(
                            self.dec.compare(&sin, &(&s.slope * &cos)),
                            Outcome::ProvenCoincident(_)
                        ) {
                            found = Some(q);
                            break;
                        }
                    }
                    found.ok_or(IgesError::UnrepresentableDefinition(
                        "cone semi-angle has no proved finite-decimal degree encoding",
                    ))?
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
                self.spline_surface(g)?
            }
            Surface::BSpline(SplineSupport::BezierExtrusion(wall)) => {
                self.spline_surface(wall.carrier())?
            }
            s => return Err(IgesError::UnsupportedSurface(s.kind())),
        };
        self.surfaces.insert(id, entity);
        Ok(entity)
    }
    /// A whole B-spline surface, with its own knots, weights and controls.
    fn spline_surface(&mut self, g: &BSplineSurface) -> Result<usize, IgesError> {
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
            text(0),
            text(0),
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
        let (a, b) = match (edge.start, edge.end) {
            (Some(a), Some(b)) => (self.vertex(a)?, self.vertex(b)?),
            (None, None) => {
                let Curve::Circle(ref c) = curve else {
                    return Err(IgesError::UnrepresentableDefinition("unbounded line trim"));
                };
                let p =
                    self.position(&Curve::Circle(c.clone()).parameter_origin(self.model.geom()))?;
                let i = self.add_vertex(p);
                self.added += 1;
                (i, i)
            }
            _ => return Err(IgesError::InvalidTopology("one-ended edge".into())),
        };
        let (curve, same) = match curve {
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
                let weights = c
                    .weights()
                    .map(|w| ex::rational(w, self.dec))
                    .collect::<Result<Vec<_>, _>>()?;
                let polynomial = weights.iter().all(|w| *w == weights[0]);
                let mut values = vec![
                    text(c.control_count() - 1),
                    text(c.degree()),
                    text(0),
                    text(0),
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
                for end in c.domain() {
                    values.push(text(ex::decimal(end)?));
                }
                values.extend([text(0), text(0), text(0)]);
                (self.graph.add(126, 0, values), edge.sense == Sense::Same)
            }
            c => return Err(IgesError::UnsupportedCurve(c.kind())),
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
        let mut x = self.unit(&c.ref_dir)?;
        let mut z = self.unit(&c.normal)?;
        let radius = self.number(&c.radius_sq.sqrt())?;
        if radius <= Rational::zero() {
            return Err(IgesError::UnrepresentableDefinition(
                "nonpositive circle radius",
            ));
        }
        if a != b {
            // A type-100 arc's native range starts at its local start angle.
            // Give finite arcs a zero start so [0,T] pcurves have the same
            // range even when the retained circle uses another reference ray.
            let start = if same { a } else { b };
            x = ex::sub(&self.points[start - 1], &center).map(|v| &v / &radius);
            let off = &(&ex::dot(&x, &x) - &Rational::one()) * &radius;
            let tilt = &ex::dot(&x, &z) * &radius;
            if !self.settles(off) || !self.settles(tilt) {
                return Err(IgesError::UnrepresentableDefinition(
                    "arc start is not on its circle",
                ));
            }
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
    /// The parameter wire of a face on a cylinder or a cone that does not close
    /// round the axis. Its edges are arcs square to the axis and generators, in
    /// any number. The branch of each angle comes from the directed arcs, never
    /// from a fit: a vertex keeps one angle, and an arc adds whole turns.
    fn axial_sector(&mut self, f: &catallax_topology::Face) -> Result<usize, IgesError> {
        let bad = || {
            IgesError::UnrepresentableDefinition(
                "a trimmed cylinder or cone face needs one loop of circular arcs square to its axis and straight generators",
            )
        };
        if f.loops.len() != 1 {
            return Err(bad());
        }
        let Loop::Coedges(mut cs) = self.model.loop_(f.loops[0]).clone() else {
            return Err(bad());
        };
        if f.sense == Sense::Reversed {
            cs.reverse();
        }
        let surface = self.model.geom().surface(f.surface).clone();
        let (origin, axis, reference, radius, slope) = match &surface {
            Surface::Cylinder(c) => (
                self.origin(&c.origin)?,
                self.unit(&c.axis)?,
                self.unit(&c.ref_dir)?,
                Some(self.number(&c.radius())?),
                None,
            ),
            Surface::Cone(c) => (
                self.origin(&c.apex)?,
                self.unit(&c.axis)?,
                self.unit(&c.ref_dir)?,
                None,
                Some(ex::rational(&c.slope, self.dec)?),
            ),
            _ => unreachable!(),
        };
        if !self.settles(ex::dot(&axis, &reference)) {
            return Err(bad());
        }
        let transverse = ex::cross(&axis, &reference);
        let turn = Rational::from_i64(360);
        let mut uses = Vec::new();
        let mut levels = BTreeMap::new();
        for coedge in cs {
            let c = self.model.coedge(coedge).clone();
            let edge = self.model.edge(c.edge).clone();
            let (Some(start), Some(end)) = (edge.start, edge.end) else {
                return Err(bad());
            };
            let (index, same) = self.edge(c.edge)?;
            let orientation = ((c.sense == Sense::Same) == same) == (f.sense == Sense::Same);
            let forward = (c.sense == Sense::Same) == (f.sense == Sense::Same);
            let (a, b) = if forward { (start, end) } else { (end, start) };
            let (a, b) = (self.vertex(a)?, self.vertex(b)?);
            for v in [a, b] {
                if levels.contains_key(&v) {
                    continue;
                }
                let d = ex::sub(&self.points[v - 1], &origin);
                let height = ex::dot(&d, &axis);
                let radial = std::array::from_fn(|i| &d[i] - &(&height * &axis[i]));
                let r = if let Some(slope) = &slope {
                    if height <= Rational::zero() || slope <= &Rational::zero() {
                        return Err(bad()); // Apex and opposite nappe are outside this slice.
                    }
                    &height * slope
                } else {
                    radius.clone().unwrap()
                };
                if r <= Rational::zero() {
                    return Err(bad());
                }
                // A vertex off the radius by `e` has `d.d - r r` near `2 r e`.
                let off = &(&ex::dot(&radial, &radial) - &(&r * &r)) / &r;
                if !self.settles(off) {
                    return Err(bad());
                }
                let x = ex::dot(&radial, &reference);
                let y = ex::dot(&radial, &transverse);
                let (mut u, mut angle_error) = ex::degrees(&x, &y, self.dec)?;
                // Rounding can leave a vertex just short of the whole turn and
                // the next one along its generator at zero.
                let short = &turn - &u;
                if self.settles(&(&r * &short) / &Rational::from_i64(50)) {
                    angle_error = &angle_error + &short;
                    u = Rational::zero();
                }
                // A degree is less than a fiftieth of a radian.
                self.trim_error = self
                    .trim_error
                    .clone()
                    .max(&(&r * &angle_error) / &Rational::from_i64(50));
                let level = if slope.is_some() {
                    let root = Real::from(ex::dot(&d, &d)).sqrt();
                    let ball = self.dec.enclose_at(&root, 160)?;
                    let (lower, _) = ball.mid().to_decimal_bounds(25);
                    let q = Rational::parse(&lower).unwrap();
                    let mut error = (&q - &ball.lo()).abs().max((&q - &ball.hi()).abs());
                    match self.dec.compare(&root, &Real::from(q.clone())) {
                        Outcome::ProvenCoincident(_) => error = Rational::zero(),
                        Outcome::Refused(r) => return Err(r.into()),
                        _ => {}
                    }
                    self.trim_error = self.trim_error.clone().max(error);
                    q
                } else {
                    self.shortened(height.clone())?
                };
                levels.insert(v, (u, level, height, r));
            }
            let (ua, va, ha, r) = levels[&a].clone();
            let (ub, vb, hb, _) = levels[&b].clone();
            // The way along the circle for a turn in degrees, or a little more.
            let along = |turn: &Rational| &(&r * turn) / &Rational::from_i64(50);
            let (delta, end) = match self.model.geom().curve(edge.curve).clone() {
                Curve::Circle(circle) => {
                    let center = self.position(&circle.center)?;
                    let normal = self.unit(&circle.normal)?;
                    let expected = std::array::from_fn(|i| &origin[i] + &(&ha * &axis[i]));
                    let lean = ex::bound(&ex::cross(&normal, &axis));
                    if !self.settles(&ha - &hb)
                        || !self.settles(ex::bound(&ex::sub(&center, &expected)))
                        || !self.settles(lean)
                    {
                        return Err(bad());
                    }
                    let increasing = (ex::dot(&normal, &axis) > Rational::zero()) == orientation;
                    let mut delta = &ub - &ua;
                    if increasing && delta < Rational::zero() {
                        delta = &delta + &turn;
                    } else if !increasing && delta > Rational::zero() {
                        delta = &delta - &turn;
                    }
                    if along(&delta.abs()) <= self.slack() {
                        return Err(bad());
                    }
                    let exact = catallax_numbers::Ball::pi_checked(160, self.dec)?
                        * catallax_numbers::Ball::from_rational(
                            &(&delta.abs() / &Rational::from_i64(180)),
                            160,
                        );
                    let (t, _) = exact.mid().to_decimal_bounds(17);
                    let t = Rational::parse(&t).unwrap();
                    let error = (&t - &exact.lo()).abs().max((&t - &exact.hi()).abs());
                    self.parameter_error = self.parameter_error.clone().max(&self.bound * &error);
                    (delta, t)
                }
                Curve::Line(_) => {
                    if !self.settles(along(&(&ua - &ub)))
                        || va == vb
                        || (&ha - &hb).abs() <= self.slack()
                    {
                        return Err(bad());
                    }
                    // Use the same bounded [0,1] range for the shared 3D
                    // generator and its pcurve, including reversed coedges.
                    let Value::Text(curve) = &self.edge_rows[(index - 1) * 5] else {
                        unreachable!()
                    };
                    let curve = curve.parse::<usize>().unwrap();
                    let entity = &mut self.graph.entities[(curve - 1) / 2];
                    if entity.kind == 110 {
                        let mut segment = vec![
                            text(1),
                            text(1),
                            text(0),
                            text(0),
                            text(1),
                            text(0),
                            text(0),
                            text(0),
                            text(1),
                            text(1),
                            text(1),
                            text(1),
                        ];
                        segment.append(&mut entity.values);
                        segment.extend([text(0), text(1), text(0), text(0), text(0)]);
                        entity.kind = 126;
                        entity.values = segment;
                    }
                    (&ub - &ua, Rational::one())
                }
                _ => return Err(bad()),
            };
            uses.push((index, orientation, a, b, delta, end));
        }
        // The edges must meet end to end and come back without a turn round the
        // axis. Each vertex has one angle, so the sum is then exactly zero.
        if (0..uses.len()).any(|i| uses[i].3 != uses[(i + 1) % uses.len()].2)
            || !uses
                .iter()
                .fold(Rational::zero(), |sum, x| &sum + &x.4)
                .is_zero()
        {
            return Err(bad());
        }
        let mut u = levels[&uses[0].2].0.clone();
        let mut values = vec![uses.len().into()];
        for (index, orientation, a, b, delta, end) in uses {
            let next = &u + &delta;
            let pc = self.graph.add(
                126,
                0,
                vec![
                    text(1),
                    text(1),
                    text(1),
                    text(0),
                    text(1),
                    text(0),
                    text(0),
                    text(0),
                    text(ex::decimal(&end)?),
                    text(ex::decimal(&end)?),
                    text(1),
                    text(1),
                    text(ex::decimal(&u)?),
                    Value::Length(levels[&a].1.clone()),
                    text(0),
                    text(ex::decimal(&next)?),
                    Value::Length(levels[&b].1.clone()),
                    text(0),
                    text(0),
                    text(ex::decimal(&end)?),
                    text(0),
                    text(0),
                    text(1),
                ],
            );
            values.extend([
                0usize.into(),
                self.edge_list.into(),
                index.into(),
                usize::from(orientation).into(),
                1usize.into(),
                1usize.into(),
                pc.into(),
            ]);
            u = next;
        }
        Ok(self.graph.add(508, 1, values))
    }
    /// Writes a face. A definition that cannot be written names it.
    fn face(&mut self, id: FaceId) -> Result<usize, IgesError> {
        self.face_entity(id)
            .map_err(|error| on_face(self.model, id, error))
    }
    fn face_entity(&mut self, id: FaceId) -> Result<usize, IgesError> {
        let f = self.model.face(id).clone();
        let mut loops = Vec::new();
        if matches!(
            self.model.geom().surface(f.surface),
            Surface::Sphere(_) | Surface::Torus(_)
        ) {
            return self.round_face(&f);
        }
        if f.loops.is_empty() {
            return Err(IgesError::UnrepresentableDefinition("unbounded face"));
        }
        // A periodic band uses one seam twice in opposite senses, joining the
        // two circular boundaries into a single closed parameter-space wire.
        let rings: Option<Vec<_>> = f
            .loops
            .iter()
            .map(|lp| {
                let Loop::Coedges(cs) = self.model.loop_(*lp) else {
                    return None;
                };
                if cs.len() != 1 {
                    return None;
                }
                let c = self.model.coedge(cs[0]).clone();
                let e = self.model.edge(c.edge);
                if e.start.is_some() || e.end.is_some() {
                    return None;
                }
                Some(c)
            })
            .collect();
        let periodic = matches!(
            self.model.geom().surface(f.surface),
            Surface::Cylinder(_) | Surface::Cone(_)
        );
        if let Some(rings) = rings.filter(|r| periodic && r.len() == 2) {
            let mut uses = Vec::new();
            let mut vertices = Vec::new();
            for c in rings {
                let (index, same) = self.edge(c.edge)?;
                let Value::Text(v) = &self.edge_rows[(index - 1) * 5 + 2] else {
                    unreachable!()
                };
                vertices.push(v.parse::<usize>().unwrap());
                let orient = ((c.sense == Sense::Same) == same) == (f.sense == Sense::Same);
                uses.push((index, orient));
            }
            let [a, b] = [vertices[0], vertices[1]];
            let pa = self.points[a - 1].clone();
            let pb = self.points[b - 1].clone();
            let residual = match self.model.geom().surface(f.surface).clone() {
                Surface::Cylinder(c) => ex::cross(&ex::sub(&pa, &pb), &self.unit(&c.axis)?),
                Surface::Cone(c) => {
                    let p = self.origin(&c.apex)?;
                    ex::cross(&ex::sub(&pa, &p), &ex::sub(&pb, &p))
                }
                _ => unreachable!(),
            };
            if !self.settles(ex::bound(&residual)) {
                return Err(IgesError::UnrepresentableDefinition(
                    "ring vertices do not share a proved generatrix",
                ));
            }
            let mut line = lengths(pa.clone());
            line.extend(lengths(pb.clone()));
            let mut segment = vec![
                text(1),
                text(1),
                text(0),
                text(0),
                text(1),
                text(0),
                text(0),
                text(0),
                text(1),
                text(1),
                text(1),
                text(1),
            ];
            segment.extend(line);
            segment.extend([text(0), text(1), text(0), text(0), text(0)]);
            let curve = self.graph.add(126, 0, segment);
            let seam = self.edge_rows.len() / 5 + 1;
            self.edge_rows.extend([
                curve.into(),
                self.vertex_list.into(),
                a.into(),
                self.vertex_list.into(),
                b.into(),
            ]);
            self.seams += 1;
            // IGES 192/194 use degrees for U. Integer 0 and 360 encode a
            // full period exactly, without a rounded value of pi.
            let mut levels = Vec::new();
            let (origin, axis, reference) = match self.model.geom().surface(f.surface).clone() {
                Surface::Cylinder(c) => (c.origin, c.axis, c.ref_dir),
                Surface::Cone(c) => (c.apex, c.axis, c.ref_dir),
                _ => unreachable!(),
            };
            let origin = self.origin(&origin)?;
            let axis = self.unit(&axis)?;
            let reference = self.unit(&reference)?;
            for v in [a, b] {
                let d = ex::sub(&self.points[v - 1], &origin);
                let height = ex::dot(&d, &axis);
                let radial = std::array::from_fn(|i| &d[i] - &(&height * &axis[i]));
                let off = ex::bound(&ex::cross(&radial, &reference));
                if !self.settles(off) || ex::dot(&radial, &reference) <= Rational::zero() {
                    return Err(IgesError::UnrepresentableDefinition(
                        "periodic seam differs from the retained reference ray",
                    ));
                }
                let level = if matches!(self.model.geom().surface(f.surface), Surface::Cylinder(_))
                {
                    self.shortened(height)?
                } else {
                    let squared = ex::dot(&d, &d);
                    let root = Real::from(squared).sqrt();
                    let ball = self.dec.enclose_at(&root, 160)?;
                    let (lower, _) = ball.mid().to_decimal_bounds(25);
                    let q = Rational::parse(&lower).unwrap();
                    let mut error = (&q - &ball.lo()).abs().max((&q - &ball.hi()).abs());
                    match self.dec.compare(&root, &Real::from(q.clone())) {
                        Outcome::ProvenCoincident(_) => error = Rational::zero(),
                        Outcome::Refused(refusal) => return Err(refusal.into()),
                        _ => {}
                    }
                    self.trim_error = self.trim_error.clone().max(error);
                    q
                };
                levels.push(level);
            }
            if levels[0] == levels[1] {
                return Err(IgesError::UnrepresentableDefinition(
                    "rounded periodic domain collapsed",
                ));
            }
            let Loop::Coedges(cs) = self.model.loop_(f.loops[0]) else {
                unreachable!()
            };
            let Curve::Circle(first_circle) = self
                .model
                .geom()
                .curve(self.model.edge(self.model.coedge(cs[0]).edge).curve)
            else {
                unreachable!()
            };
            let circle_normal = first_circle.normal.clone();
            let circle_normal = self.unit(&circle_normal)?;
            let agrees = ex::dot(&circle_normal, &axis) > Rational::zero();
            let ua = if uses[0].1 == agrees { 0 } else { 360 };
            let ub = 360 - ua;
            let mut values = vec![4usize.into()];
            for ((index, orientation), (u0, v0, u1, v1)) in [
                (uses[0], (ua, levels[0].clone(), ub, levels[0].clone())),
                ((seam, true), (ub, levels[0].clone(), ub, levels[1].clone())),
                (uses[1], (ub, levels[1].clone(), ua, levels[1].clone())),
                (
                    (seam, false),
                    (ua, levels[1].clone(), ua, levels[0].clone()),
                ),
            ] {
                // Parameter curves follow the LOOP direction (IGES 508).
                // A bounded degree-one curve keeps a positive parameter range
                // when the reader reverses a coedge; an infinite type-110 line
                // reverses its range to [-L,0] and breaks shared SameRange data.
                let end = if index == seam {
                    Rational::one()
                } else {
                    let pi = catallax_numbers::Ball::pi_checked(160, self.dec)?;
                    let tau = &pi + &pi;
                    let (t, _) = tau.mid().to_decimal_bounds(17);
                    let t = Rational::parse(&t).unwrap();
                    let angle_error = (&t - &tau.lo()).abs().max((&t - &tau.hi()).abs());
                    self.parameter_error =
                        self.parameter_error.clone().max(&self.bound * &angle_error);
                    t
                };
                let end = ex::decimal(&end)?;
                let pc = self.graph.add(
                    126,
                    0,
                    vec![
                        text(1),
                        text(1),
                        text(1),
                        text(0),
                        text(1),
                        text(0),
                        text(0),
                        text(0),
                        text(&end),
                        text(&end),
                        text(1),
                        text(1),
                        text(u0),
                        Value::Length(v0),
                        text(0),
                        text(u1),
                        Value::Length(v1),
                        text(0),
                        text(0),
                        text(end),
                        text(0),
                        text(0),
                        text(1),
                    ],
                );
                values.extend([
                    0usize.into(),
                    self.edge_list.into(),
                    index.into(),
                    usize::from(orientation).into(),
                    1usize.into(),
                    1usize.into(),
                    pc.into(),
                ]);
            }
            loops.push(self.graph.add(508, 1, values));
        } else if periodic {
            loops.push(self.axial_sector(&f)?);
        } else {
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
                        values.push(cs.len().into());
                        for c in cs {
                            let c = self.model.coedge(c).clone();
                            let (e, same) = self.edge(c.edge)?;
                            let orient =
                                ((c.sense == Sense::Same) == same) == (f.sense == Sense::Same);
                            values.extend([
                                0usize.into(),
                                self.edge_list.into(),
                                e.into(),
                                usize::from(orient).into(),
                                0usize.into(),
                            ]);
                        }
                    }
                }
                loops.push(self.graph.add(508, 1, values));
            }
        }
        let s = self.surface(f.surface)?;
        // Catallax boundaries have no distinguished outer loop; IGES permits
        // flag zero. Their orientation selects the finite face and its holes.
        let mut values = vec![s.into(), loops.len().into(), 0usize.into()];
        values.extend(loops.into_iter().map(Value::from));
        self.faces += 1;
        Ok(self.graph.add(510, 1, values))
    }
    fn shell(&mut self, id: ShellId) -> Result<usize, IgesError> {
        let faces = self.model.shell(id).faces.clone();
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
            let entity = self.face(f)?;
            self.style(f, entity)?;
            values.push(entity.into());
            values.push(usize::from(self.model.face(f).sense == Sense::Same).into());
        }
        let form = if uses.values().all(|n| *n == 2) { 1 } else { 2 };
        Ok(self.graph.add(514, form, values))
    }
    /// Attaches a NAME property (type 406 form 15) to `entity` through the
    /// property pointers after its parameters, with no associativities.
    fn name(&mut self, entity: usize, name: Option<&String>) -> Result<(), IgesError> {
        let Some(name) = name else {
            return Ok(());
        };
        // A delimiter could split the name across parameter records.
        if !name.is_ascii() || name.contains([',', ';']) {
            return Err(IgesError::UnrepresentableDefinition(
                "an IGES name is ASCII without commas or semicolons and the body name is not",
            ));
        }
        let property = self.graph.add(
            406,
            15,
            vec![text(1), text(format!("{}H{name}", name.len()))],
        );
        self.graph.entities[(entity - 1) / 2]
            .values
            .extend([text(0), text(1), text(property)]);
        Ok(())
    }
    /// Writes a face's level and colour into its directory entry.
    fn style(&mut self, face: FaceId, entity: usize) -> Result<(), IgesError> {
        let Some(style) = self.styles.get(&face) else {
            return Ok(());
        };
        let index = (entity - 1) / 2;
        if let Some(layer) = &style.layer {
            let level = layer.parse::<usize>().ok().filter(|l| *l > 0).ok_or(
                IgesError::UnrepresentableDefinition(
                    "an IGES level is a positive number and the layer name is not one",
                ),
            )?;
            self.graph.entities[index].level = level;
        }
        if let Some(colour) = &style.colour {
            let value = match standard_colour(colour) {
                Some(number) => number,
                None => -i64::try_from(self.colour(colour)?).expect("directory pointer fits"),
            };
            self.graph.entities[index].colour = value;
        }
        Ok(())
    }
    /// One colour definition (type 314) per distinct colour, in percent.
    fn colour(&mut self, colour: &[Rational; 3]) -> Result<usize, IgesError> {
        if let Some(id) = self.colours.get(colour) {
            return Ok(*id);
        }
        let hundred = Rational::from_i64(100);
        let mut values = Vec::with_capacity(3);
        for part in colour {
            if *part < Rational::zero() || *part > Rational::one() {
                return Err(IgesError::UnrepresentableDefinition(
                    "a colour component outside 0 to 1",
                ));
            }
            values.push(text(ex::decimal(&(part * &hundred))?));
        }
        let id = self.graph.add(314, 0, values);
        self.colours.insert(colour.clone(), id);
        Ok(id)
    }
}

/// The IGES standard colour number of a colour, 1 (black) to 8 (white).
fn standard_colour(colour: &[Rational; 3]) -> Option<i64> {
    let bits = colour
        .iter()
        .map(|c| {
            if c.is_zero() {
                Some(0)
            } else if *c == Rational::one() {
                Some(1)
            } else {
                None
            }
        })
        .collect::<Option<Vec<u8>>>()?;
    Some(match bits.as_slice() {
        [0, 0, 0] => 1,
        [1, 0, 0] => 2,
        [0, 1, 0] => 3,
        [0, 0, 1] => 4,
        [1, 1, 0] => 5,
        [1, 0, 1] => 6,
        [0, 1, 1] => 7,
        _ => 8,
    })
}
