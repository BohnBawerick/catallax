//! A body within a tolerance as STEP.
//!
//! Every number is the binary64 nearest to the body's own, as the shortest decimal that
//! is read as it. The copies of an edge on its faces are those the body stores, and the
//! header records the tolerance the caller states. Nothing is fitted and nothing is
//! measured: whoever writes a body so judges the file.

use std::collections::{BTreeMap, BTreeSet, HashMap};

use catallax_numbers::{Decider, Rational, Real, Refusal};
use catallax_shapes::{
    BSplineCurve, BSplineSurface, ChartedCurve, ChartedSurface, Cone, Curve, CurveId, Point3,
    RevolvedSurface, Surface, SurfaceId, Vector3,
};
use catallax_topology::{
    BodyId, BodyKind, CoedgeId, EdgeId, FaceId, Loop, LoopId, Model, Sense, ShellId, TracePath,
    VertexId,
};

use crate::document::{BREP, MILLI, Preamble, render};
use crate::graph::{Field, Graph, Id, boolean, refs, string, text};
use crate::number::decimal;

/// What the first string of the header begins with. It is for a person.
pub const STAMP: &str = "catallax numerical approximate";
/// What the second begins with: the record of the tolerance.
pub const RECORD: &str = "catallax recorded tolerance";
/// What the string begins with that says how far healing moved a corner.
pub const MOVED: &str = "catallax moved corners";

/// The header's string for a part of which healing moved a corner so far, in the
/// file's length unit.
pub fn moved_note(moved: f64) -> String {
    format!("{MOVED};moved_mm={moved:?}")
}

/// What the file says beside the shape.
#[derive(Clone, Copy, Debug)]
pub struct MeasuredStepOptions<'a> {
    /// The product's name. It may not be empty in a file.
    pub product_name: &'a str,
    /// The name of the solid itself, or an empty one.
    pub solid_name: &'a str,
    /// How closely edges and corners meet their faces, in millimetres.
    pub tolerance: f64,
    /// The part of it that is the rounding of the numbers.
    pub rounding: f64,
    /// How far healing moved a corner, or zero.
    pub moved: f64,
}

/// Where a body's faces and edges are in its file.
#[derive(Clone, Debug, Default)]
pub struct MeasuredStepReport {
    /// The `ADVANCED_FACE` of each face.
    pub faces: BTreeMap<FaceId, u64>,
    /// The `EDGE_CURVE` of each edge.
    pub edges: BTreeMap<EdgeId, u64>,
    /// The `PCURVE` of each coedge on a face that is not a plane.
    pub pcurves: BTreeMap<CoedgeId, u64>,
    /// How far up from its tip a cone's written origin is. The second parameter in the
    /// file is less by that than the body's.
    pub heights: BTreeMap<FaceId, Rational>,
}

/// A file of [`write_measured_step`] with every point in space moved by `by`, in
/// millimetres. Nothing else in it depends on where the body stands: directions, lengths and
/// the numbers in the surfaces' parameters are those of the body.
pub fn move_measured_step(file: &[u8], by: [f64; 3]) -> Vec<u8> {
    // An entity is a line, and a name in quotes spells a quote twice.
    const POINT: &str = "=CARTESIAN_POINT('',(";
    let lines = || file.split_inclusive(|byte| *byte == b'\n');
    let text = || lines().filter_map(|line| std::str::from_utf8(line).ok());
    // The frame of the representation is not a place of the body: other programs move all
    // that is in the representation by it.
    let frame = text()
        .filter_map(|line| line.split_once("SHAPE_REPRESENTATION("))
        .find_map(|(_, rest)| rest.rsplit_once(",(")?.1.split([',', ')']).next())
        .and_then(|placement| {
            let start = format!("{placement}=AXIS2_PLACEMENT_3D('',");
            text().find_map(|line| line.strip_prefix(&start)?.split(',').next())
        });
    let mut out = Vec::with_capacity(file.len() + file.len() / 8);
    for line in lines() {
        let moved = std::str::from_utf8(line).ok().and_then(|line| {
            let (id, rest) = line.split_once(POINT)?;
            let (numbers, end) = rest.split_once(')')?;
            let digits = id.strip_prefix('#')?;
            if !digits.bytes().all(|b| b.is_ascii_digit()) || frame == Some(id) {
                return None;
            }
            let numbers: Vec<f64> = numbers
                .split(',')
                .map(|x| x.parse().ok())
                .collect::<Option<_>>()?;
            let [x, y, z]: [f64; 3] = numbers.try_into().ok()?;
            let all = [x + by[0], y + by[1], z + by[2]].map(number);
            Some(format!("{id}{POINT}{}){end}", all.join(",")))
        });
        match moved {
            Some(moved) => out.extend_from_slice(moved.as_bytes()),
            None => out.extend_from_slice(line),
        }
    }
    out
}

/// Writes one body.
pub fn write_measured_step(
    model: &Model,
    body: BodyId,
    options: &MeasuredStepOptions,
    dec: &mut Decider,
    out: &mut impl std::io::Write,
) -> Result<MeasuredStepReport, Refusal> {
    let mut writer = Writer {
        model,
        dec,
        graph: Graph::default(),
        points: HashMap::new(),
        vertices: BTreeMap::new(),
        shared: BTreeMap::new(),
        flat: None,
        heights: BTreeMap::new(),
        ends: Vec::new(),
        sides: BTreeSet::new(),
    };
    let (items, representation, places) = writer.body(body, options.solid_name)?;
    let (mut graph, heights) = (writer.graph, writer.heights);
    let tolerance = options.tolerance;
    let uncertainty = decimal(&format!("{:?}", tolerance.max(options.moved).max(1e-7)));
    let preamble = Preamble::add(
        &mut graph,
        options.product_name,
        representation,
        &items,
        Some((
            &uncertainty,
            "'how closely the faces, edges and corners meet'",
        )),
        MILLI,
        false,
    );
    let layout = preamble.layout(&graph, &items, &[]);
    let place = graph.places(&layout);
    let mut description = vec![
        format!(
            "{STAMP};source=part;source_tolerance_mm={tolerance:?};complete_body_bound=unestablished"
        ),
        format!(
            "{RECORD};rounding_error_mm={:?};recorded_tolerance_mm={tolerance:?}",
            options.rounding
        ),
    ];
    if options.moved > 0.0 {
        description.push(moved_note(options.moved));
    }
    let description: Vec<&str> = description.iter().map(String::as_str).collect();
    let file = render(&graph, &layout, options.product_name, &description);
    out.write_all(file.as_bytes())
        .map_err(|error| Refusal::new("step.io-error", error.to_string()))?;
    let Places {
        faces,
        edges,
        pcurves,
    } = places;
    Ok(MeasuredStepReport {
        faces: faces.into_iter().map(|(k, id)| (k, place(id))).collect(),
        edges: edges.into_iter().map(|(k, id)| (k, place(id))).collect(),
        pcurves: pcurves.into_iter().map(|(k, id)| (k, place(id))).collect(),
        heights,
    })
}

/// Which of a seam's two curves in a surface's parameters OpenCASCADE's
/// reader has for a use that goes the seam's own way in a face and a
/// boundary that are not turned round: the first as the file lists them, or
/// the second. It goes by where the first starts, the way from there to its
/// end, and where the second starts ("ShapeAnalysis_Curve::
/// SelectForwardSeam"): the one that has the other on its left, told by the
/// first part of the way where that is not nothing, and by the second part
/// only then. "None" where the first has no length, which that reader does
/// not read.
pub fn takes_first(p: [f64; 2], way: [f64; 2], q: [f64; 2]) -> Option<bool> {
    if way[0] > 0.0 {
        Some(p[1] < q[1])
    } else if way[0] < 0.0 {
        Some(p[1] >= q[1])
    } else if way[1] > 0.0 {
        Some(p[0] > q[0])
    } else if way[1] < 0.0 {
        Some(p[0] <= q[0])
    } else {
        None
    }
}

#[derive(Default)]
struct Places {
    faces: BTreeMap<FaceId, Id>,
    edges: BTreeMap<EdgeId, Id>,
    pcurves: BTreeMap<CoedgeId, Id>,
}

/// A use of an edge by a face, with its curve in the face's parameters: where that
/// starts, and the way from there to its end.
#[derive(Clone, Copy)]
struct Copied {
    face: FaceId,
    forward: bool,
    curve: Option<(Id, [f64; 2], [f64; 2])>,
}

struct Writer<'a> {
    model: &'a Model,
    dec: &'a mut Decider,
    graph: Graph,
    /// The points of splines written so far, by the bits of their numbers.
    points: HashMap<Vec<u64>, Id>,
    vertices: BTreeMap<VertexId, Id>,
    shared: BTreeMap<VertexId, VertexId>,
    /// What the curves in a surface's parameters are in.
    flat: Option<Id>,
    heights: BTreeMap<FaceId, Rational>,
    /// Where the curves written so far in the parameters of the face at hand
    /// end.
    ends: Vec<[f64; 2]>,
    /// The uses of the face at hand that are the two sides of a seam.
    sides: BTreeSet<CoedgeId>,
}

/// How near two ends of curves in a face's parameters are one place, as a
/// share of the numbers themselves: the last digits of a number, and far under
/// what any reader resolves.
const SAME_END: f64 = 1e-12;

fn unwritten(what: impl Into<String>) -> Refusal {
    Refusal::new("step.unwritten-shape", what)
}

fn number(x: f64) -> String {
    decimal(&format!("{:?}", x + 0.0))
}

fn list(all: &[f64]) -> Field {
    let all: Vec<String> = all.iter().map(|x| number(*x)).collect();
    text(format!("({})", all.join(",")))
}

fn counts(all: &[usize]) -> Field {
    let all: Vec<String> = all.iter().map(usize::to_string).collect();
    text(format!("({})", all.join(",")))
}

/// The number a decimal of the file is read as.
fn read(x: f64) -> Result<Rational, Refusal> {
    Rational::parse(&format!("{x:?}")).map_err(|_| unwritten(format!("{x} is no length")))
}

fn uneven(w: &[f64]) -> bool {
    w.iter().any(|x| (x - w[0]).abs() > 1e-15 * w[0].abs())
}

/// The knots of a spline with how often each is there.
fn knots(all: &[Rational]) -> (Field, Field) {
    let (mut values, mut times): (Vec<f64>, Vec<usize>) = (Vec::new(), Vec::new());
    for k in all.iter().map(Rational::to_f64_nearest) {
        if values.last().is_some_and(|last| k <= *last) {
            *times.last_mut().expect("a knot") += 1;
        } else {
            values.push(k);
            times.push(1);
        }
    }
    (counts(&times), list(&values))
}

/// A direction of one millimetre, as it is where it is that long but for rounding.
fn unit(d: [f64; 3]) -> [f64; 3] {
    let size = d.iter().map(|x| x * x).sum::<f64>().sqrt();
    if (size - 1.0).abs() <= 4.0 * f64::EPSILON {
        d
    } else {
        d.map(|x| x / size)
    }
}

/// How near its tip a cone is written from the tip itself, in millimetres.
const TIP: f64 = 1e-6;

/// A radius of few digits within `room` of one. The body has its cones from their tips, so
/// where the file's is measured from is free, and a radius that is found from the shape
/// alone is found again when the file is read and written once more. For that the digits
/// are cut away from the ties that drawn lengths have.
fn short_radius(own: f64, room: f64) -> f64 {
    let scale = own.log10().floor() as i32;
    (1..=16)
        .find_map(|digits| {
            let power = scale + 1 - digits;
            let whole = (own * 10f64.powi(-power) + 0.37).floor();
            let short: f64 = format!("{whole}e{power}").parse().ok()?;
            (short > 0.0 && (short - own).abs() <= room).then_some(short)
        })
        .unwrap_or(own)
}

impl Writer<'_> {
    fn near(&self, value: &Real) -> Result<f64, Refusal> {
        match value.rational_ref() {
            Some(value) => Ok(value.to_f64_nearest()),
            None => Ok(self.dec.enclose_at(value, 128)?.mid().to_f64_nearest()),
        }
    }
    fn exact(&self, value: &Real) -> Result<Rational, Refusal> {
        match value.rational_ref() {
            Some(value) => Ok(value.clone()),
            None => Ok(self.dec.enclose_at(value, 128)?.mid().clone()),
        }
    }
    /// The root of a square, which is the length itself where that is a binary64.
    fn root(&self, square: &Real) -> Result<f64, Refusal> {
        self.near(square).map(f64::sqrt)
    }
    fn place(&self, p: &Point3) -> Result<[f64; 3], Refusal> {
        Ok([self.near(&p.x)?, self.near(&p.y)?, self.near(&p.z)?])
    }
    fn way(&self, d: &Vector3) -> Result<[f64; 3], Refusal> {
        Ok([self.near(&d.x)?, self.near(&d.y)?, self.near(&d.z)?])
    }

    fn point(&mut self, p: &[f64]) -> Id {
        self.graph.add("CARTESIAN_POINT", vec![text("''"), list(p)])
    }
    /// A point of a spline, written once: neighbours have the points of the side
    /// between them in common, and a file is read back by its length.
    fn control(&mut self, p: &[f64]) -> Id {
        let bits: Vec<u64> = p.iter().map(|x| (x + 0.0).to_bits()).collect();
        if let Some(id) = self.points.get(&bits) {
            return *id;
        }
        let id = self.point(p);
        self.points.insert(bits, id);
        id
    }
    fn direction(&mut self, d: [f64; 3]) -> Id {
        self.graph.add("DIRECTION", vec![text("''"), list(&d)])
    }
    fn placed(&mut self, o: [f64; 3], axis: &Vector3, x: &Vector3) -> Result<Id, Refusal> {
        let (axis, x) = (unit(self.way(axis)?), unit(self.way(x)?));
        let (o, z, x) = (self.point(&o), self.direction(axis), self.direction(x));
        Ok(self.graph.add(
            "AXIS2_PLACEMENT_3D",
            vec![text("''"), o.into(), z.into(), x.into()],
        ))
    }
    fn placement(&mut self, o: &Point3, axis: &Vector3, x: &Vector3) -> Result<Id, Refusal> {
        let o = self.place(o)?;
        self.placed(o, axis, x)
    }
    /// A shape about a frame, with its lengths.
    fn about(&mut self, name: &'static str, frame: Id, lengths: &[f64]) -> Id {
        let mut fields = vec![text("''"), frame.into()];
        fields.extend(lengths.iter().map(|x| text(number(*x))));
        self.graph.add(name, fields)
    }

    /// A spline, in space or in a surface's parameters.
    fn spline(
        &mut self,
        curve: &BSplineCurve,
        place: impl Fn(&Self, &Point3) -> Result<Vec<f64>, Refusal>,
    ) -> Result<Id, Refusal> {
        let places = curve.controls().map(|p| place(self, p));
        let places = places.collect::<Result<Vec<_>, _>>()?;
        self.spline_at(curve, &places)
    }
    /// A spline whose controls stand at the given places.
    fn spline_at(&mut self, curve: &BSplineCurve, places: &[Vec<f64>]) -> Result<Id, Refusal> {
        let controls: Vec<Id> = places.iter().map(|p| self.control(p)).collect();
        let weights = curve.weights().map(|w| self.near(w));
        let weights = weights.collect::<Result<Vec<_>, _>>()?;
        Ok(self.spelled_spline(curve.degree(), &controls, &weights, knots(curve.knots())))
    }
    /// The two ends of a coedge's curve in its face's parameters, where that
    /// curve is a straight one.
    fn straight(&self, face: FaceId, coedge: CoedgeId) -> Option<[[f64; 2]; 2]> {
        let TracePath::Straight(ends) = &self.model.trace(coedge)?.path else {
            return None;
        };
        let lower = |v: &Rational| match self.heights.get(&face) {
            Some(height) => (v - height).to_f64_nearest(),
            None => v.to_f64_nearest(),
        };
        Some(ends.each_ref().map(|[u, v]| [u.to_f64_nearest(), lower(v)]))
    }
    /// The place where a curve in the parameters of the face at hand ends, as
    /// the face's seam and its earlier curves have it. Two curves that end at
    /// one corner are each traced to it their own way, and their ends differ
    /// in the last digits. Where the two also touch there, as a hole's
    /// boundary does that touches a rim, the one then ends a hair across the
    /// other: a reader finds two boundaries that cross beside their corner
    /// and cuts a piece of that length off one of them. Written with one
    /// number they meet and do not cross. The two sides of a seam are where
    /// the parameters begin and end, exactly a turn apart: they keep their own
    /// ends, and the others take theirs.
    fn end(&mut self, p: [f64; 2]) -> [f64; 2] {
        let same = |a: f64, b: f64| (a - b).abs() <= SAME_END * (1.0 + a.abs().max(b.abs()));
        let known = self
            .ends
            .iter()
            .find(|q| same(q[0], p[0]) && same(q[1], p[1]));
        if let Some(known) = known {
            return *known;
        }
        self.ends.push(p);
        p
    }
    fn spelled_spline(
        &mut self,
        degree: usize,
        controls: &[Id],
        weights: &[f64],
        (times, knots): (Field, Field),
    ) -> Id {
        let whole = |first: Vec<Field>| {
            let own = [
                text(degree.to_string()),
                refs(controls.iter().copied()),
                text(".UNSPECIFIED."),
                boolean(false),
                boolean(false),
            ];
            first.into_iter().chain(own).collect::<Vec<_>>()
        };
        let last = vec![times, knots, text(".UNSPECIFIED.")];
        if !uneven(weights) {
            let mut fields = whole(vec![text("''")]);
            fields.extend(last);
            return self.graph.add("B_SPLINE_CURVE_WITH_KNOTS", fields);
        }
        self.graph.add_complex(vec![
            ("BOUNDED_CURVE", vec![]),
            ("B_SPLINE_CURVE", whole(vec![])),
            ("B_SPLINE_CURVE_WITH_KNOTS", last),
            ("CURVE", vec![]),
            ("GEOMETRIC_REPRESENTATION_ITEM", vec![]),
            ("RATIONAL_B_SPLINE_CURVE", vec![list(weights)]),
            ("REPRESENTATION_ITEM", vec![text("''")]),
        ])
    }

    fn curve(&mut self, curve: &Curve) -> Result<Id, Refusal> {
        Ok(match curve {
            Curve::Line(line) => {
                let (o, d) = (self.place(&line.origin)?, self.way(&line.dir)?);
                let size = d.iter().map(|x| x * x).sum::<f64>().sqrt();
                let (o, d) = (self.point(&o), self.direction(d.map(|x| x / size)));
                let along = self
                    .graph
                    .add("VECTOR", vec![text("''"), d.into(), text(number(size))]);
                self.graph
                    .add("LINE", vec![text("''"), o.into(), along.into()])
            }
            Curve::Circle(c) => {
                let frame = self.placement(&c.center, &c.normal, &c.ref_dir)?;
                let radius = self.root(&c.radius_sq)?;
                self.about("CIRCLE", frame, &[radius])
            }
            Curve::Ellipse(c) => {
                let frame = self.placement(&c.center, &c.normal, &c.major_dir)?;
                let half = [self.root(&c.major_sq)?, self.root(&c.minor_sq)?];
                self.about("ELLIPSE", frame, &half)
            }
            Curve::Charted(ChartedCurve::Hyperbola(c)) => {
                let frame = self.placement(&c.center, &c.normal, &c.major_dir)?;
                let half = [self.root(&c.major_sq)?, self.root(&c.minor_sq)?];
                self.about("HYPERBOLA", frame, &half)
            }
            Curve::Charted(ChartedCurve::Parabola(c)) => {
                let frame = self.placement(&c.vertex, &c.normal, &c.axis_dir)?;
                let focal = self.near(&c.focal)?;
                self.about("PARABOLA", frame, &[focal])
            }
            Curve::BSpline(c) => self.spline(c, |own, p| own.place(p).map(Vec::from))?,
            other => return Err(unwritten(format!("a curve of kind {:?}", other.kind()))),
        })
    }

    fn patch(&mut self, patch: &BSplineSurface) -> Result<Id, Refusal> {
        let [_, across] = patch.control_count();
        let mut controls = Vec::with_capacity(patch.controls().len());
        for p in patch.controls() {
            let p = self.place(p)?;
            controls.push(self.control(&p));
        }
        let weights = patch.weights().iter().map(|w| self.near(w));
        let weights = weights.collect::<Result<Vec<_>, _>>()?;
        let [du, dv] = patch.degrees();
        let whole = |first: Vec<Field>| {
            let rows = controls.chunks(across).map(|row| refs(row.iter().copied()));
            let own = [
                text(du.to_string()),
                text(dv.to_string()),
                Field::List(rows.collect()),
                text(".UNSPECIFIED."),
                boolean(false),
                boolean(false),
                boolean(false),
            ];
            first.into_iter().chain(own).collect::<Vec<_>>()
        };
        let [(mu, ku), (mv, kv)] = patch.knots().map(knots);
        let last = vec![mu, mv, ku, kv, text(".UNSPECIFIED.")];
        if !uneven(&weights) {
            let mut fields = whole(vec![text("''")]);
            fields.extend(last);
            return Ok(self.graph.add("B_SPLINE_SURFACE_WITH_KNOTS", fields));
        }
        let rows = weights.chunks(across).map(list).collect();
        Ok(self.graph.add_complex(vec![
            ("BOUNDED_SURFACE", vec![]),
            ("B_SPLINE_SURFACE", whole(vec![])),
            ("B_SPLINE_SURFACE_WITH_KNOTS", last),
            ("GEOMETRIC_REPRESENTATION_ITEM", vec![]),
            ("RATIONAL_B_SPLINE_SURFACE", vec![Field::List(rows)]),
            ("REPRESENTATION_ITEM", vec![text("''")]),
            ("SURFACE", vec![]),
        ]))
    }

    fn turned(&mut self, turned: &RevolvedSurface, form: SurfaceId) -> Result<Id, Refusal> {
        let own = self.curve(turned.curve())?;
        let turn = matches!(turned.curve(), Curve::Circle(_) | Curve::Ellipse(_))
            .then_some(std::f64::consts::TAU);
        let straight = matches!(turned.curve(), Curve::Line(_));
        let [_, range] = self.model.geom().surface_form(form, self.dec)?.limits();
        let own = if turn.is_none() && !straight {
            own
        } else {
            let part = match turned.part() {
                Some([a, b]) => [self.near(a)?, self.near(b)?],
                None => range
                    .or(turn.map(|turn| [0.0, turn]))
                    .ok_or_else(|| unwritten("a line turned with no end"))?,
            };
            let ends = part
                .map(|t| Field::List(vec![Field::Typed("PARAMETER_VALUE", vec![text(number(t))])]));
            let [a, b] = ends;
            self.graph.add(
                "TRIMMED_CURVE",
                vec![
                    text("''"),
                    own.into(),
                    a,
                    b,
                    boolean(true),
                    text(".PARAMETER."),
                ],
            )
        };
        let (o, z) = (self.place(turned.origin())?, unit(self.way(turned.axis())?));
        let (o, z) = (self.point(&o), self.direction(z));
        let axis = self
            .graph
            .add("AXIS1_PLACEMENT", vec![text("''"), o.into(), z.into()]);
        Ok(self.graph.add(
            "SURFACE_OF_REVOLUTION",
            vec![text("''"), own.into(), axis.into()],
        ))
    }

    /// A cone, and how far up from its tip it is written from: where it has a radius of
    /// few digits, near the lowest corner of its face, or the tip where the face goes to
    /// that.
    fn cone(&mut self, cone: &Cone, corners: &[VertexId]) -> Result<(Id, Rational), Refusal> {
        let axis = [&cone.axis.x, &cone.axis.y, &cone.axis.z];
        let axis: [Rational; 3] = [
            self.exact(axis[0])?,
            self.exact(axis[1])?,
            self.exact(axis[2])?,
        ];
        let tip = [
            self.exact(&cone.apex.x)?,
            self.exact(&cone.apex.y)?,
            self.exact(&cone.apex.z)?,
        ];
        let slope = self.exact(&cone.slope)?;
        let square = (axis.iter()).fold(Rational::zero(), |sum, z| &sum + &(z * z));
        let off = &square - &Rational::one();
        let long = if off.to_f64_nearest().abs() <= 1e-14 {
            Rational::one()
        } else {
            let root = Rational::from_f64_exact(square.to_f64_nearest().sqrt())
                .ok_or_else(|| unwritten("a cone's axis has no length"))?;
            (&root + &(&square / &root)).mul_pow2(-1)
        };
        let (mut low, mut high): (Option<Rational>, Option<Rational>) = (None, None);
        for v in corners {
            let p = self.model.geom().position(self.model.vertex(*v).point);
            let p = [self.exact(&p.x)?, self.exact(&p.y)?, self.exact(&p.z)?];
            let up = (0..3).fold(Rational::zero(), |sum, i| {
                &sum + &(&(&p[i] - &tip[i]) * &axis[i])
            });
            let up = &up / &long;
            if low.as_ref().is_none_or(|low| up < *low) {
                low = Some(up.clone());
            }
            if high.as_ref().is_none_or(|high| up > *high) {
                high = Some(up);
            }
        }
        let steep = slope.to_f64_nearest();
        let (radius, height) = match (low, high) {
            (Some(low), Some(high)) if low.to_f64_nearest() > TIP => {
                let own = (&low * &slope).to_f64_nearest();
                let least = 1e-3 * own.min(low.to_f64_nearest());
                let extent = (&high - &low).to_f64_nearest().max(least);
                // No round share, for the same reason as the digits.
                let radius = short_radius(own, 0.131_827_3 * steep * extent);
                (radius, &read(radius)? / &slope)
            }
            _ => (0.0, Rational::zero()),
        };
        let origin: [f64; 3] =
            std::array::from_fn(|i| (&tip[i] + &(&(&axis[i] * &height) / &long)).to_f64_nearest());
        let frame = self.placed(origin, &cone.axis, &cone.ref_dir)?;
        let cone = self.about("CONICAL_SURFACE", frame, &[radius, libm::atan(steep)]);
        Ok((cone, height))
    }

    fn surface(&mut self, face: FaceId, corners: &[VertexId]) -> Result<Id, Refusal> {
        let id = self.model.face(face).surface;
        Ok(match self.model.geom().surface(id) {
            Surface::Plane(s) => {
                let frame = self.placement(&s.origin, &s.normal, &s.ref_dir)?;
                self.about("PLANE", frame, &[])
            }
            Surface::Cylinder(s) => {
                let frame = self.placement(&s.origin, &s.axis, &s.ref_dir)?;
                let radius = self.root(&s.radius_sq)?;
                self.about("CYLINDRICAL_SURFACE", frame, &[radius])
            }
            Surface::Cone(s) => {
                let (cone, height) = self.cone(s, corners)?;
                self.heights.insert(face, height);
                cone
            }
            Surface::Sphere(s) => {
                let frame = self.placement(&s.center, &s.axis, &s.ref_dir)?;
                let radius = self.near(&s.radius)?;
                self.about("SPHERICAL_SURFACE", frame, &[radius])
            }
            Surface::Torus(s) => {
                let frame = self.placement(&s.center, &s.axis, &s.ref_dir)?;
                let radii = [self.near(&s.major)?, self.near(&s.minor)?];
                self.about("TOROIDAL_SURFACE", frame, &radii)
            }
            Surface::Charted(ChartedSurface::Spline(patch)) => self.patch(patch)?,
            Surface::Charted(ChartedSurface::Revolved(turned)) => self.turned(turned, id)?,
            other => return Err(unwritten(format!("a surface of kind {:?}", other.kind()))),
        })
    }

    /// The curve of a coedge in the parameters of its face.
    fn copied(
        &mut self,
        face: FaceId,
        coedge: CoedgeId,
        surface: Id,
    ) -> Result<(Id, [f64; 2], [f64; 2]), Refusal> {
        let missing = || unwritten("an edge has no copy on a face that is not a plane");
        let trace = self.model.trace(coedge).ok_or_else(missing)?;
        let height = self.heights.get(&face).cloned();
        let lower = |v: &Rational| match &height {
            Some(height) => (v - height).to_f64_nearest(),
            None => v.to_f64_nearest(),
        };
        let curve = match &trace.path {
            TracePath::Straight(_) => {
                let range = self.range(self.model.coedge(coedge).edge)?;
                // With an end at each end of it: OpenCASCADE takes some arcs a turn before
                // their range, and has an endless line a turn away there; beside a spline
                // it drops one.
                let mut ends = self.straight(face, coedge).ok_or_else(missing)?;
                if !self.sides.contains(&coedge) {
                    ends = ends.map(|p| self.end(p));
                }
                let controls = ends.map(|p| self.control(&p));
                let knots = (counts(&[2, 2]), list(&range));
                (self.spelled_spline(1, &controls, &[1.0; 2], knots), ends)
            }
            TracePath::Curve(curve) => {
                let place = |own: &Self, p: &Point3| -> Result<Vec<f64>, Refusal> {
                    Ok(vec![own.near(&p.x)?, lower(&own.exact(&p.y)?)])
                };
                let places = curve.controls().map(|p| place(self, p));
                let mut places = places.collect::<Result<Vec<_>, _>>()?;
                let last = places.len().checked_sub(1).ok_or_else(missing)?;
                let (a, b) = (
                    self.end([places[0][0], places[0][1]]),
                    self.end([places[last][0], places[last][1]]),
                );
                (places[0], places[last]) = (a.to_vec(), b.to_vec());
                (self.spline_at(curve, &places)?, [a, b])
            }
        };
        let (curve, [a, b]) = curve;
        let flat = *self.flat.get_or_insert_with(|| {
            self.graph.add_complex(vec![
                ("GEOMETRIC_REPRESENTATION_CONTEXT", vec![text("2")]),
                ("PARAMETRIC_REPRESENTATION_CONTEXT", vec![]),
                (
                    "REPRESENTATION_CONTEXT",
                    vec![text("'2D SPACE'"), text("''")],
                ),
            ])
        });
        let shape = self.graph.add(
            "DEFINITIONAL_REPRESENTATION",
            vec![text("''"), refs([curve]), flat.into()],
        );
        let own = self
            .graph
            .add("PCURVE", vec![text("''"), surface.into(), shape.into()]);
        Ok((own, a, [b[0] - a[0], b[1] - a[1]]))
    }

    fn range(&self, edge: EdgeId) -> Result<[f64; 2], Refusal> {
        let range = self.model.edge_range(edge);
        let range = range.ok_or_else(|| unwritten("an edge has no range on its curve"))?;
        Ok(range.each_ref().map(Rational::to_f64_nearest))
    }

    fn vertex(&mut self, v: VertexId) -> Result<Id, Refusal> {
        let v = self.shared.get(&v).copied().unwrap_or(v);
        if let Some(id) = self.vertices.get(&v) {
            return Ok(*id);
        }
        let place = self.place(&self.model.geom().position(self.model.vertex(v).point))?;
        let id = self.corner(&place);
        self.vertices.insert(v, id);
        Ok(id)
    }
    fn corner(&mut self, place: &[f64; 3]) -> Id {
        let point = self.point(place);
        self.graph
            .add("VERTEX_POINT", vec![text("''"), point.into()])
    }

    /// The curve of an edge with its copies on its faces, and the edge.
    fn edge(&mut self, edge: EdgeId, uses: &[Copied]) -> Result<Id, Refusal> {
        let own = self.model.edge(edge);
        let (Some(start), Some(end)) = (own.start, own.end) else {
            return Err(unwritten("an edge has no corner"));
        };
        let mut curve = self.curve_of(own.curve)?;
        let mut copies: Vec<(bool, Id, [f64; 2], [f64; 2])> = uses
            .iter()
            .filter_map(|u| u.curve.map(|(id, p, way)| (u.forward, id, p, way)))
            .collect();
        if !copies.is_empty() {
            let seam = matches!(uses, [a, b] if a.face == b.face);
            // A seam has two copies in one face, and nothing in the file says which use
            // each is for. The copy of the use that goes the edge's own way is written
            // first, as OpenCASCADE writes them, unless its reader then has them the
            // wrong way round: where a seam leans, as one of an opened part may, that
            // reader goes by the order ([`takes_first`]).
            if seam && let [a, b] = copies[..] {
                // The use the reader's choice is for: the one that goes the seam's way,
                // or against it in a face that looks against its surface. Whether the
                // reader has that use's copy for it with the two in this order.
                let chosen = self.model.face(uses[0].face).sense == Sense::Same;
                let right = |x: &(bool, Id, [f64; 2], [f64; 2]),
                             y: &(bool, Id, [f64; 2], [f64; 2])| {
                    takes_first(x.2, x.3, y.2) == Some(x.0 == chosen)
                };
                let [x, y] = if a.0 { [a, b] } else { [b, a] };
                copies = if right(&x, &y) || !right(&y, &x) {
                    vec![x, y]
                } else {
                    vec![y, x]
                };
            }
            curve = self.graph.add(
                if seam { "SEAM_CURVE" } else { "SURFACE_CURVE" },
                vec![
                    text("''"),
                    curve.into(),
                    refs(copies.into_iter().map(|copy| copy.1)),
                    text(".CURVE_3D."),
                ],
            );
        }
        let (start, end) = (self.vertex(start)?, self.vertex(end)?);
        Ok(self.graph.add(
            "EDGE_CURVE",
            vec![
                text("''"),
                start.into(),
                end.into(),
                curve.into(),
                boolean(own.sense == Sense::Same),
            ],
        ))
    }
    fn curve_of(&mut self, id: CurveId) -> Result<Id, Refusal> {
        let model = self.model;
        self.curve(model.geom().curve(id))
    }

    /// The boundary round the outside of a face, where one is. Bands and closed faces
    /// have none.
    fn outer(&mut self, face: FaceId) -> Result<Option<LoopId>, Refusal> {
        let own = self.model.face(face);
        if let [only] = own.loops[..] {
            return Ok(matches!(self.model.loop_(only), Loop::Coedges(_)).then_some(only));
        }
        let Surface::Plane(plane) = self.model.geom().surface(own.surface) else {
            return Ok(None);
        };
        let up = self.way(&plane.normal)?;
        let up = up.map(|x| if own.sense == Sense::Same { x } else { -x });
        // A boundary runs round the outside the one way and round a hole the other, so
        // the area it holds, seen from outside the body, is more than nothing for one
        // alone.
        let mut best: Option<(f64, LoopId)> = None;
        let from = self.place(&plane.origin)?;
        for row in &own.loops {
            let Loop::Coedges(uses) = self.model.loop_(*row) else {
                continue;
            };
            let mut along: Vec<[f64; 3]> = Vec::new();
            for coedge in uses {
                self.dec.charge_work(1)?;
                let coedge = self.model.coedge(*coedge);
                let [a, b] = self.range(coedge.edge)?;
                let edge = self.model.edge(coedge.edge);
                let curve = (self.model.geom()).curve_form(edge.curve, self.dec)?;
                let curve = curve.ok_or_else(|| unwritten("a curve has no parameters"))?;
                let straight = matches!(self.model.geom().curve(edge.curve), Curve::Line(_));
                let steps = if straight { 1 } else { 32 };
                let mut points: Vec<[f64; 3]> = (0..=steps)
                    .map(|k| curve.point(a + (b - a) * f64::from(k) / f64::from(steps)))
                    .collect();
                if coedge.sense != edge.sense {
                    points.reverse();
                }
                along.extend(points);
            }
            let off = |p: &[f64; 3]| -> [f64; 3] { std::array::from_fn(|i| p[i] - from[i]) };
            let mut area = 0.0;
            for (k, p) in along.iter().enumerate() {
                let (p, q) = (off(p), off(&along[(k + 1) % along.len()]));
                area += up[0] * (p[1] * q[2] - p[2] * q[1])
                    + up[1] * (p[2] * q[0] - p[0] * q[2])
                    + up[2] * (p[0] * q[1] - p[1] * q[0]);
            }
            if best.is_none_or(|(most, _)| area > most) {
                best = Some((area, *row));
            }
        }
        Ok(best.map(|best| best.1))
    }

    /// The point a face with no boundary hangs from: the pole a ball starts from, or
    /// where the parameters of another surface do.
    fn start(&mut self, face: FaceId) -> Result<[f64; 3], Refusal> {
        let id = self.model.face(face).surface;
        if let Surface::Sphere(s) = self.model.geom().surface(id) {
            let (o, r) = (self.place(&s.center)?, self.near(&s.radius)?);
            let axis = unit(self.way(&s.axis)?);
            return Ok(std::array::from_fn(|i| o[i] - axis[i] * r));
        }
        let form = self.model.geom().surface_form(id, self.dec)?;
        let low = form.limits().map(|range| range.map_or(0.0, |[low, _]| low));
        Ok(form.point(low))
    }

    fn face(
        &mut self,
        face: FaceId,
        surface: Id,
        edges: &BTreeMap<EdgeId, Id>,
    ) -> Result<Id, Refusal> {
        let own = self.model.face(face);
        let outer = self.outer(face)?;
        let mut bounds = Vec::with_capacity(own.loops.len().max(1));
        if own.loops.is_empty() {
            let place = self.start(face)?;
            let corner = self.corner(&place);
            bounds.push((
                "FACE_BOUND",
                self.graph
                    .add("VERTEX_LOOP", vec![text("''"), corner.into()]),
            ));
        }
        for row in &own.loops {
            let round = match self.model.loop_(*row) {
                Loop::Vertex(v) => {
                    let corner = self.vertex(*v)?;
                    self.graph
                        .add("VERTEX_LOOP", vec![text("''"), corner.into()])
                }
                Loop::Coedges(uses) => {
                    let uses: Vec<Id> = uses
                        .iter()
                        .map(|c| {
                            let coedge = self.model.coedge(*c);
                            self.graph.add(
                                "ORIENTED_EDGE",
                                vec![
                                    text("''"),
                                    text("*"),
                                    text("*"),
                                    edges[&coedge.edge].into(),
                                    boolean(coedge.sense == Sense::Same),
                                ],
                            )
                        })
                        .collect();
                    self.graph.add("EDGE_LOOP", vec![text("''"), refs(uses)])
                }
            };
            let kind = if outer == Some(*row) {
                "FACE_OUTER_BOUND"
            } else {
                "FACE_BOUND"
            };
            bounds.push((kind, round));
        }
        let bounds: Vec<Id> = bounds
            .into_iter()
            .map(|(kind, row)| {
                self.graph
                    .add(kind, vec![text("''"), row.into(), boolean(true)])
            })
            .collect();
        Ok(self.graph.add(
            "ADVANCED_FACE",
            vec![
                text("''"),
                refs(bounds),
                surface.into(),
                boolean(own.sense == Sense::Same),
            ],
        ))
    }

    /// The faces and edges of a shell.
    fn shell(&mut self, shell: ShellId, sheet: bool, places: &mut Places) -> Result<Id, Refusal> {
        let model = self.model;
        let faces = &model.shell(shell).faces;
        let shared = model.touching_corners(faces, |v| -> Result<_, Refusal> {
            let place = self.place(&model.geom().position(model.vertex(v).point))?;
            Ok(place.map(|x| (x + 0.0).to_bits()))
        })?;
        self.shared.extend(shared);
        let mut order: Vec<EdgeId> = Vec::new();
        let mut uses: BTreeMap<EdgeId, Vec<Copied>> = BTreeMap::new();
        let mut surfaces = Vec::with_capacity(faces.len());
        for &face in faces {
            self.dec.charge_work(1)?;
            let rows = &model.face(face).loops;
            let coedges: Vec<CoedgeId> = rows
                .iter()
                .filter_map(|row| match model.loop_(*row) {
                    Loop::Coedges(uses) => Some(uses.iter().copied()),
                    Loop::Vertex(_) => None,
                })
                .flatten()
                .collect();
            let mut corners: Vec<VertexId> = coedges
                .iter()
                .flat_map(|c| {
                    let edge = model.edge(model.coedge(*c).edge);
                    edge.start.into_iter().chain(edge.end)
                })
                .collect();
            corners.extend(rows.iter().filter_map(|row| match model.loop_(*row) {
                Loop::Vertex(v) => Some(*v),
                Loop::Coedges(_) => None,
            }));
            let surface = self.surface(face, &corners)?;
            surfaces.push(surface);
            // The sides of the face's seams, and where they end: every other
            // curve of the face that ends there ends on them.
            let twice = |c: &&CoedgeId| {
                let edge = model.coedge(**c).edge;
                coedges
                    .iter()
                    .filter(|d| model.coedge(**d).edge == edge)
                    .count()
                    == 2
            };
            self.sides = coedges.iter().filter(twice).copied().collect();
            self.ends = (self.sides.iter())
                .filter_map(|c| self.straight(face, *c))
                .flatten()
                .collect();
            let flat = matches!(
                model.geom().surface(model.face(face).surface),
                Surface::Plane(_)
            );
            for c in coedges {
                self.dec.charge_work(1)?;
                let coedge = model.coedge(c);
                let curve = if flat {
                    None
                } else {
                    let copied = self.copied(face, c, surface)?;
                    places.pcurves.insert(c, copied.0);
                    Some(copied)
                };
                let all = uses.entry(coedge.edge).or_default();
                if all.is_empty() {
                    order.push(coedge.edge);
                }
                all.push(Copied {
                    face,
                    forward: coedge.sense == Sense::Same,
                    curve,
                });
            }
        }
        for edge in order {
            let own = self.edge(edge, &uses[&edge])?;
            places.edges.insert(edge, own);
        }
        let mut written = Vec::with_capacity(faces.len());
        for (&face, surface) in faces.iter().zip(surfaces) {
            let own = self.face(face, surface, &places.edges)?;
            places.faces.insert(face, own);
            written.push(own);
        }
        let open = sheet && uses.values().any(|uses| uses.len() < 2);
        let kind = if open { "OPEN_SHELL" } else { "CLOSED_SHELL" };
        Ok(self.graph.add(kind, vec![text("''"), refs(written)]))
    }

    /// The shells of a body as solids of one part, each void in the solid round it, or a
    /// sheet's as one surface model.
    fn body(
        &mut self,
        body: BodyId,
        name: &str,
    ) -> Result<(Vec<Id>, &'static str, Places), Refusal> {
        let own = self.model.body(body);
        if !own.wires.is_empty() {
            return Err(unwritten("a body with wires"));
        }
        let mut places = Places::default();
        let name = string(name);
        let mut items = Vec::new();
        let mut loose = Vec::new();
        for lump in &own.lumps {
            let mut shells = Vec::new();
            for shell in &self.model.lump(*lump).shells {
                shells.push(self.shell(*shell, own.kind == BodyKind::Surface, &mut places)?);
            }
            if own.kind == BodyKind::Surface {
                loose.extend(shells);
                continue;
            }
            let (whole, voids) = shells
                .split_first()
                .ok_or_else(|| unwritten("a solid with no shell"))?;
            let mut fields = vec![text(name.clone()), (*whole).into()];
            items.push(if voids.is_empty() {
                self.graph.add("MANIFOLD_SOLID_BREP", fields)
            } else {
                let voids: Vec<Id> = voids
                    .iter()
                    .map(|void| {
                        self.graph.add(
                            "ORIENTED_CLOSED_SHELL",
                            vec![text("''"), text("*"), (*void).into(), boolean(true)],
                        )
                    })
                    .collect();
                fields.push(refs(voids));
                self.graph.add("BREP_WITH_VOIDS", fields)
            });
        }
        if own.kind != BodyKind::Surface {
            return Ok((items, BREP, places));
        }
        let model = self
            .graph
            .add("SHELL_BASED_SURFACE_MODEL", vec![text(name), refs(loose)]);
        let kind = "MANIFOLD_SURFACE_SHAPE_REPRESENTATION";
        Ok((vec![model], kind, places))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The radius a cone is written from is short, near the shape's own, and the same for
    /// one the last digits of the shape's own differ from.
    #[test]
    fn a_cone_has_a_short_radius_that_is_found_again() {
        for (own, room, short) in [
            (5.0, 0.13, 5.0),
            (4.87, 0.131_827_3, 5.0),
            (2.5, 0.1, 2.5),
            (0.35, 0.01, 0.35),
            (12.500_000_4, 1e-3, 12.5),
            (999.99, 0.1, 1000.0),
            (1.0 / 3.0, 1e-6, 0.333_333),
        ] {
            assert!((short_radius(own, room) - short).abs() <= room, "{own}");
            for near in [own, own * (1.0 + 4e-16), own * (1.0 - 4e-16)] {
                let found = short_radius(near, room);
                assert_eq!(found.to_bits(), short_radius(own, room).to_bits(), "{near}");
            }
            let again = short_radius(short_radius(own, room), room);
            assert_eq!(again.to_bits(), short_radius(own, room).to_bits());
        }
    }
}
