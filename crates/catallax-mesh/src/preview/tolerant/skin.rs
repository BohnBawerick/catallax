//! The boundary of a tolerant body for [`crate::skin`].
//!
//! Lines, conics, splines and the plain surfaces are read from what the file
//! says of them, in binary64. Only a curve or surface with no such form asks
//! for the body's native carriers, which cost work.

use std::f64::consts::TAU;

use catallax_import::{Curve, Placement, Surface, tolerant::TolerantEdge};

use super::*;
use crate::float::{
    DisplaySurface as FloatSurface,
    evaluate::{Projector, align, cross, dot, norm, scale, sub, unit},
    spline::{SplineEdge, step_net},
};
use crate::skin::{Reach, Skin, SkinFace, SkinUse, Wall, fitted};

/// A surface whose normal at a point needs no parameters.
enum Plain {
    Plane(P),
    /// A cylinder or cone.
    Round(Wall),
    Sphere(P),
    /// Its centre, axis and larger radius.
    Torus(P, P, f64),
}

impl Plain {
    fn of(surface: &Surface) -> Option<Self> {
        let axis = |place: &Placement| unit(point(&place.axis).ok()?);
        let round = |place: &Placement, radius: &Rational, slope: f64| {
            Some(Self::Round(Wall {
                point: point(&place.origin).ok()?,
                axis: axis(place)?,
                radius: radius.to_f64_nearest(),
                slope,
            }))
        };
        match surface {
            Surface::Plane(place) => axis(place).map(Self::Plane),
            Surface::Cylinder(place, radius) => round(place, radius, 0.0),
            Surface::Cone45(place, radius) => round(place, radius, 1.0),
            Surface::Cone(place, radius, angle) => {
                let written = angle.value.to_f64_nearest();
                let angle = if angle.degrees {
                    written.to_radians()
                } else {
                    written
                };
                round(place, radius, libm::tan(angle))
            }
            Surface::Sphere(place, _) => Some(Self::Sphere(point(&place.origin).ok()?)),
            Surface::Torus(place, major, _) | Surface::TorusSheet(place, major, _) => {
                Some(Self::Torus(
                    point(&place.origin).ok()?,
                    axis(place)?,
                    major.to_f64_nearest(),
                ))
            }
            Surface::Retained(_) | Surface::BSpline(_) => None,
        }
    }

    fn wall(&self) -> Option<Wall> {
        match self {
            Self::Round(wall) => Some(*wall),
            _ => None,
        }
    }

    /// The normal of the surface itself, away from its axis or centre.
    fn normal(&self, place: P) -> Option<P> {
        match self {
            Self::Plane(normal) => Some(*normal),
            Self::Round(wall) => {
                let off = unit(wall.split(place).1)?;
                Some(sub(off, scale(wall.axis, wall.slope)))
            }
            Self::Sphere(centre) => Some(sub(place, *centre)),
            Self::Torus(centre, axis, major) => {
                let from = sub(place, *centre);
                let level = sub(from, scale(*axis, dot(from, *axis)));
                Some(sub(from, scale(unit(level)?, *major)))
            }
        }
    }
}

/// What a face's normals are asked of.
enum Form {
    Plain(Plain),
    Spline(FloatSurface),
    Carrier(Box<Carrier>),
}

/// A spline or a carrier, asked by parameters.
enum Chart<'a> {
    Spline(Box<Projector<'a>>),
    Carrier(&'a Carrier),
}

impl Chart<'_> {
    /// How far each parameter goes, and its turn where it closes.
    fn whole(&self) -> ([Option<[f64; 2]>; 2], [Option<f64>; 2]) {
        match self {
            Self::Spline(chart) => (chart.domain, chart.periods),
            Self::Carrier(carrier) => {
                let (periods, limits) = carrier.charts();
                let turn = |axis: usize| periods[axis].map(|period| [0.0, period]);
                (
                    std::array::from_fn(|axis| limits[axis].or(turn(axis))),
                    periods,
                )
            }
        }
    }

    /// The place at given parameters and the surface's own normal there.
    fn at(&mut self, uv: Uv, dec: &mut Decider) -> Result<Option<(P, P)>, Refusal> {
        Ok(match self {
            Self::Spline(chart) => {
                let (place, [du, dv]) = chart.jet(chart.canonical(uv));
                unit(cross(du, dv)).map(|normal| (place, normal))
            }
            Self::Carrier(carrier) => {
                let place = optional(carrier.position(uv, dec))?;
                let normal = optional(carrier.normal(uv, dec))?.and_then(unit);
                place.zip(normal)
            }
        })
    }

    /// The parameters of a point, sought near the last ones or a first guess.
    fn seek(
        &mut self,
        place: P,
        (last, guess): (Option<Uv>, Uv),
        slack: f64,
        dec: &mut Decider,
    ) -> Result<Uv, Refusal> {
        Ok(match self {
            Self::Spline(chart) => {
                let near = last.unwrap_or(guess);
                let mut uv = chart.project(place, Some(near));
                for axis in 0..2 {
                    if let Some(period) = chart.periods[axis] {
                        uv[axis] = align(uv[axis], near[axis], period);
                    }
                }
                uv
            }
            Self::Carrier(carrier) => {
                let Carrier::Native(chart) = &**carrier else {
                    return Ok(guess);
                };
                let mut best = optional(chart.project(place, Some(last.unwrap_or(guess)), dec))?;
                if last.is_some() && best.is_none_or(|(_, off)| off > slack) {
                    let other = optional(chart.project(place, Some(guess), dec))?;
                    if let Some((_, off)) = other
                        && best.is_none_or(|(_, least)| off < least)
                    {
                        best = other;
                    }
                }
                best.map_or(guess, |(uv, _)| uv)
            }
        })
    }
}

/// A face's surface, ready to be asked for normals out of the material.
struct Side {
    form: Form,
    /// One, or minus one where the face looks against its surface.
    turn: f64,
    /// Whether it is a cylinder or cone, or looks like one between its edges.
    round: bool,
}

impl Side {
    fn chart(&self) -> Option<Chart<'_>> {
        match &self.form {
            Form::Plain(_) => None,
            Form::Spline(net) => {
                Projector::new(net, None).map(|chart| Chart::Spline(Box::new(chart)))
            }
            Form::Carrier(carrier) => Some(Chart::Carrier(carrier)),
        }
    }

    fn outward(&self, normal: Option<P>) -> P {
        normal
            .and_then(unit)
            .map_or([0.0; 3], |normal| scale(normal, self.turn))
    }

    /// A few places of the surface between a face's edges, with the normals.
    fn inner(&self, reach: Reach, dec: &mut Decider) -> Result<Vec<(P, P)>, Refusal> {
        let mut inner = Vec::new();
        let Some(mut chart) = self.chart() else {
            return Ok(inner);
        };
        for uv in reach.or(chart.whole().0).inner() {
            if let Some((place, normal)) = chart.at(uv, dec)? {
                inner.push((place, self.outward(Some(normal))));
            }
        }
        Ok(inner)
    }
}

/// An edge read from what the file says of its curve.
enum Path {
    Line([P; 2]),
    /// Centre, the two half axes, and the angles at the start and gone round.
    Conic([P; 3], [f64; 2]),
    Spline(SplineEdge, [f64; 2]),
}

impl Path {
    fn of(curve: &Curve, same: bool, ends: [P; 2], trim: Option<&NativeTrim>) -> Option<Self> {
        let conic = |place: &Placement, [a, b]: [&Rational; 2]| {
            let centre = point(&place.origin).ok()?;
            let z = unit(point(&place.axis).ok()?)?;
            let y = unit(cross(z, unit(point(&place.ref_dir).ok()?)?))?;
            let [a, b] = [a.to_f64_nearest(), b.to_f64_nearest()];
            let x = cross(y, z);
            let [start, end] = ends.map(|end| {
                let from = sub(end, centre);
                libm::atan2(dot(from, y) / b, dot(from, x) / a)
            });
            let round = if norm(sub(ends[0], ends[1])) <= 1e-9 * a.max(b) {
                TAU
            } else if same {
                (end - start).rem_euclid(TAU)
            } else {
                (start - end).rem_euclid(TAU)
            };
            let round = if same { round } else { -round };
            Some(Self::Conic(
                [centre, scale(x, a), scale(y, b)],
                [start, round],
            ))
        };
        match curve {
            Curve::Line(..) => Some(Self::Line(ends)),
            Curve::Circle(place, radius) => conic(place, [radius, radius]),
            Curve::Ellipse(place, a, b) => conic(place, [a, b]),
            Curve::BSpline(spline) => {
                let trim = trim?;
                let mut range = [trim.samples.first()?, trim.samples.last()?]
                    .map(|sample| sample.curve.parameters[0]);
                if !trim.forward {
                    range.reverse();
                }
                Some(Self::Spline(SplineEdge::step(&spline.geometry)?, range))
            }
            Curve::Hyperbola(..) | Curve::Retained(_) => None,
        }
    }

    /// A spline read by where the edge's vertices lie on it, not by the
    /// parameters recorded for its trim.
    fn between(curve: &Curve, same: bool, ends: [P; 2], closed: bool) -> Option<Self> {
        let Curve::BSpline(spline) = curve else {
            return None;
        };
        let curve = SplineEdge::step(&spline.geometry)?;
        let breaks = curve.breaks();
        let turn = breaks[breaks.len() - 1] - breaks[0];
        let [first, mut last] = [curve.nearest(ends[0])?, curve.nearest(ends[1])?];
        // One that runs over the start of a closed curve comes out backwards.
        if closed {
            last = if same { first + turn } else { first - turn };
        } else if same && last < first {
            last += turn;
        } else if !same && last > first {
            last -= turn;
        }
        Some(Self::Spline(curve, [first, last]))
    }

    /// Points from one end to the other, each with its fraction of the way.
    fn row(&self) -> Vec<(f64, P)> {
        let share = |count: usize| (0..=count).map(move |i| i as f64 / count as f64);
        match self {
            Self::Line([a, b]) => share(4)
                .map(|f| (f, std::array::from_fn(|i| a[i] + f * (b[i] - a[i]))))
                .collect(),
            Self::Conic([centre, x, y], [start, round]) => {
                let count = (libm::ceil(round.abs() / TAU * 32.0) as usize).max(4);
                share(count)
                    .map(|f| {
                        let (s, c) = libm::sincos(start + f * round);
                        (f, std::array::from_fn(|i| centre[i] + c * x[i] + s * y[i]))
                    })
                    .collect()
            }
            Self::Spline(curve, [first, last]) => {
                let within = curve
                    .breaks()
                    .windows(2)
                    .filter(|w| w[0] < w[1] && w[1] > first.min(*last) && w[0] < first.max(*last))
                    .count();
                let breaks = curve.breaks();
                let [low, high] = [breaks[0], breaks[breaks.len() - 1]];
                let mut at = curve.evaluator();
                share((4 * within).clamp(16, 1024))
                    .map(|f| {
                        // An edge can pass the start of a closed curve.
                        let along = first + f * (last - first);
                        let over = libm::floor((along - low) / (high - low));
                        let inside = (low..=high).contains(&along);
                        let along = along - if inside { 0.0 } else { over * (high - low) };
                        (f, at(along))
                    })
                    .collect()
            }
        }
    }
}

struct Reader<'a> {
    import: &'a TolerantImport,
    index: usize,
    /// Whether the body's carriers have been asked for.
    compiled: bool,
}

impl Reader<'_> {
    fn compile(&mut self, dec: &mut Decider) -> Result<(), Refusal> {
        if !self.compiled {
            let made = self.import.compile_carriers(self.index, dec);
            made.map_err(source_error)?;
            self.compiled = true;
        }
        Ok(())
    }

    fn row(
        &mut self,
        body: &TolerantBody,
        edge: usize,
        trim: Option<&NativeTrim>,
        dec: &mut Decider,
    ) -> Result<Vec<(f64, P)>, Refusal> {
        let edge = &body.edges()[edge];
        if edge.degenerate {
            return Ok(Vec::new());
        }
        let [a, b] = edge
            .vertices
            .map(|vertex| point(&body.vertices()[vertex].source.point));
        let ends = [a?, b?];
        let same = edge.curve_same_sense;
        let plain = match &edge.curve {
            Curve::Retained(source) => source.plain_curve(dec),
            curve => Some(curve.clone()),
        };
        // One that does not run between its vertices was read wrongly.
        let recorded = body.vertices();
        let slack = edge
            .vertices
            .map(|vertex| recorded[vertex].tolerance_mm().to_f64_nearest())
            .into_iter()
            .fold(edge.tolerance_mm().to_f64_nearest(), f64::max)
            + 0.01;
        let away = |at: P, end: P| norm(sub(at, end)) > slack;
        let closed = edge.vertices[0] == edge.vertices[1];
        let sound = |row: &Vec<(f64, P)>| {
            !away(row[0].1, ends[0])
                && !away(row[row.len() - 1].1, ends[1])
                && (!closed || row.iter().any(|(_, at)| norm(sub(*at, row[0].1)) > 0.0))
        };
        if let Some(curve) = plain {
            let read = Path::of(&curve, same, ends, trim)
                .map(|path| path.row())
                .filter(sound)
                .or_else(|| {
                    let path = Path::between(&curve, same, ends, closed)?;
                    Some(path.row()).filter(sound)
                });
            if let Some(row) = read {
                return Ok(row);
            }
        }
        self.carried(edge, trim, dec)
    }

    /// An edge's points from its native carrier.
    fn carried(
        &mut self,
        edge: &TolerantEdge,
        trim: Option<&NativeTrim>,
        dec: &mut Decider,
    ) -> Result<Vec<(f64, P)>, Refusal> {
        self.compile(dec)?;
        let trim = trim.ok_or_else(|| failure("native trim evidence is missing"))?;
        let carrier = EdgeCarrier::of(self.import, edge, trim, dec)?;
        // The points are the curve's own at any spacing; this keeps the turns.
        let options = PreviewOptions {
            chord_tolerance: Rational::parse("2/5").expect("constant"),
            ..PreviewOptions::default()
        };
        edge_samples(&carrier, 8, &options, dec)
    }

    fn side(
        &mut self,
        face: &TolerantFace,
        trims: &FaceTrims<'_>,
        recorded: f64,
        dec: &mut Decider,
    ) -> Result<Side, Refusal> {
        let (surface, opposite) = match &face.surface {
            Surface::Retained(source) => source
                .plain_surface(dec)
                .map_or((None, false), |(surface, opposite)| {
                    (Some(surface), opposite)
                }),
            surface => (Some(surface.clone()), false),
        };
        let read = surface.and_then(|surface| match &surface {
            Surface::BSpline(spline) => {
                let net = FloatSurface::BSpline(step_net(&spline.geometry)?);
                Projector::new(&net, None)?;
                Some(Form::Spline(net))
            }
            surface => Plain::of(surface).map(Form::Plain),
        });
        let (form, against) = match read {
            Some(form) => (form, opposite),
            None => {
                self.compile(dec)?;
                let carrier = match face_surface(self.import, face, dec)? {
                    Some(source) => Carrier::Native(NativeChart::new(source, recorded, dec)?),
                    None => Carrier::Inferred(SourceChart::new(&face.surface, dec)?),
                };
                let against = carrier.faces_back();
                (Form::Carrier(Box::new(carrier)), against)
            }
        };
        let mut side = Side {
            round: matches!(&form, Form::Plain(plain) if plain.wall().is_some()),
            form,
            turn: if face.same_sense == against {
                -1.0
            } else {
                1.0
            },
        };
        if !matches!(side.form, Form::Plain(_)) {
            let mut reach = Reach::default();
            for boundary in 0..face.loops.len() {
                let rows = trims.get(&(face.name.as_str(), boundary));
                for sample in rows.into_iter().flatten().flat_map(|trim| &trim.samples) {
                    reach.take(sample.surface.parameters);
                }
            }
            side.round = Wall::through(&side.inner(reach, dec)?).is_some();
        }
        Ok(side)
    }
}

/// What a face's surface says beside its edges.
struct Border {
    /// The normals out of the material at the points of the edges.
    uses: Vec<SkinUse>,
    /// How much of the surface's chart the edges span.
    reach: Reach,
    /// The surface's own places nearest to those points, with the normals.
    beside: Vec<(P, P)>,
}

/// Reads a face beside its edges.
fn uses(
    body: &TolerantBody,
    face: &TolerantFace,
    side: &Side,
    (rows, trims): (&[Vec<(f64, P)>], &FaceTrims<'_>),
    (asked, slack): (bool, f64),
    dec: &mut Decider,
) -> Result<Border, Refusal> {
    let mut chart = side.chart();
    let periods = chart.as_ref().map_or([None; 2], |chart| chart.whole().1);
    let mut reach = Reach::default();
    let mut beside = Vec::new();
    let mut uses = Vec::new();
    for (boundary_index, boundary) in face.loops.iter().enumerate() {
        let trims = trims.get(&(face.name.as_str(), boundary_index));
        for (index, usage) in boundary.edges.iter().enumerate() {
            let edge = &body.edges()[usage.edge];
            if edge.degenerate {
                continue;
            }
            let row = &rows[usage.edge];
            if row.is_empty() {
                return Err(failure(format!("edge {} has no points", edge.name)));
            }
            let mut normals = Vec::with_capacity(row.len());
            let mut last = None;
            for &(fraction, place) in row {
                let normal = match (&side.form, &mut chart) {
                    _ if !asked => None,
                    (Form::Plain(plain), _) => plain.normal(place),
                    (_, None) => None,
                    (_, Some(chart)) => {
                        let trim = trims
                            .and_then(|trims| trims.get(index))
                            .ok_or_else(|| failure("native trim evidence is missing"))?;
                        let along = if usage.forward {
                            fraction
                        } else {
                            1.0 - fraction
                        };
                        let guess = trim_seed(trim, along, periods).parameters;
                        let uv = chart.seek(place, (last, guess), slack, dec)?;
                        last = Some(uv);
                        reach.take(uv);
                        let found = chart.at(uv, dec)?;
                        beside.extend(found.map(|(on, normal)| (on, side.outward(Some(normal)))));
                        found.map(|(_, normal)| normal)
                    }
                };
                normals.push(side.outward(normal));
            }
            uses.push(SkinUse {
                edge: usage.edge,
                forward: usage.forward == boundary.orientation,
                normals,
            });
        }
    }
    Ok(Border {
        uses,
        reach,
        beside,
    })
}

/// The boundary of a tolerant body, with what it takes to look for the normals
/// it does without.
pub struct TolerantSkin<'a> {
    /// The boundary itself.
    pub skin: Skin<String>,
    body: &'a TolerantBody,
    trims: FaceTrims<'a>,
    /// Points along each edge, with the fraction of the way each is at.
    rows: Vec<Vec<(f64, P)>>,
    /// For each face of the skin, its place in the body, its surface and how
    /// far off that its edges may lie.
    sides: Vec<(&'a TolerantFace, Side, f64)>,
}

impl<'a> TolerantSkin<'a> {
    pub(crate) fn read(
        import: &'a TolerantImport,
        index: usize,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        let body = import
            .bodies()
            .get(index)
            .ok_or_else(|| failure("body index is out of range"))?
            .definition();
        let (first_trim, trims) = body_trims(import, body.name());
        let mut reader = Reader {
            import,
            index,
            compiled: false,
        };
        let mut rows = Vec::with_capacity(body.edges().len());
        for (index, edge) in body.edges().iter().enumerate() {
            let trim = first_trim.get(edge.name.as_str()).copied();
            rows.push(optional(reader.row(body, index, trim, dec))?.unwrap_or_default());
        }
        let edges = rows
            .iter()
            .map(|row| row.iter().map(|(_, at)| *at).collect());
        let mut read = Self {
            skin: Skin {
                origin: [0.0; 3],
                edges: edges.collect(),
                faces: Vec::new(),
                unread: Vec::new(),
                hollows: Vec::new(),
            },
            body,
            trims,
            rows,
            sides: Vec::new(),
        };
        let faces = body.shells().iter().flat_map(|shell| &shell.faces);
        let mut found = Vec::new();
        let mut beside_wall = vec![false; read.rows.len()];
        for face in faces {
            let recorded = recorded_tolerance(body, face);
            let side = optional(reader.side(face, &read.trims, recorded, dec))?;
            let Some(side) = side else {
                read.skin.unread.push(face.name.clone());
                continue;
            };
            if side.round {
                for edge in edges_of(face) {
                    beside_wall[edge] = true;
                }
            }
            found.push((face, side, 0.01 + recorded));
        }
        for (face, side, slack) in found {
            // Finding a point on a spline is dear. A round wall and the faces
            // beside one always need it; another face waits to be asked for.
            let sought =
                matches!(side.form, Form::Plain(_)) || edges_of(face).any(|edge| beside_wall[edge]);
            match optional(read.face(face, &side, sought, slack, dec))? {
                Some(skin_face) => {
                    read.skin.faces.push(skin_face);
                    read.sides.push((face, side, slack));
                }
                None => read.skin.unread.push(face.name.clone()),
            }
        }
        let mesh = |edges: &[Vec<P>], dec: &mut Decider| {
            let mut bounds = [[f64::INFINITY; 3], [f64::NEG_INFINITY; 3]];
            for at in edges.iter().flatten() {
                for i in 0..3 {
                    bounds[0][i] = bounds[0][i].min(at[i]);
                    bounds[1][i] = bounds[1][i].max(at[i]);
                }
            }
            // Coarse: it only tells inside from outside.
            let chord = norm(sub(bounds[1], bounds[0])) / 50.0;
            let options = PreviewOptions {
                chord_tolerance: Rational::parse(&format!("{:.9}", chord.max(1e-6)))
                    .map_err(|_| failure("the body has no size"))?,
                angular_deviation: None,
                ..PreviewOptions::default()
            };
            // A body too dear to draw keeps its shells as the file has them,
            // and the work spent on trying is given back.
            let drawn = refund_on_refusal(|| {
                let filled = import.filled_to_draw(index, dec)?;
                let mesh = preview_body(&filled.model, filled.body, &options, dec)?;
                Ok::<_, Refusal>(mesh.named(&filled))
            });
            dec.check_deadline()?;
            Ok(drawn.ok())
        };
        let edges = read.skin.edges.clone();
        let turned = read.skin.place_shells(|| mesh(&edges, dec))?;
        for (face, (_, side, _)) in read.skin.faces.iter().zip(&mut read.sides) {
            if turned[face.shell] {
                side.turn = -side.turn;
            }
        }
        Ok(read)
    }

    fn face(
        &self,
        face: &TolerantFace,
        side: &Side,
        sought: bool,
        slack: f64,
        dec: &mut Decider,
    ) -> Result<SkinFace<String>, Refusal> {
        let given = (self.rows.as_slice(), &self.trims);
        let Border {
            uses,
            reach,
            mut beside,
        } = uses(self.body, face, side, given, (sought, slack), dec)?;
        let wall = match &side.form {
            Form::Plain(plain) => plain.wall(),
            _ if side.round => {
                beside.extend(side.inner(reach, dec)?);
                fitted(beside)
            }
            _ => None,
        };
        Ok(SkinFace {
            face: face.name.clone(),
            wall,
            shell: 0,
            sought,
            uses,
        })
    }

    /// Looks for the normals of faces that went without. One that cannot be
    /// read is named in [`Skin::unread`] and keeps its place.
    pub fn seek(
        &mut self,
        faces: impl IntoIterator<Item = usize>,
        dec: &mut Decider,
    ) -> Result<(), Refusal> {
        for index in faces {
            let (face, side, slack) = &self.sides[index];
            let read = optional(self.face(face, side, true, *slack, dec))?;
            let place = &mut self.skin.faces[index];
            place.sought = true;
            match read {
                Some(read) => place.uses = read.uses,
                None => self.skin.unread.push(place.face.clone()),
            }
        }
        Ok(())
    }
}

fn edges_of(face: &TolerantFace) -> impl Iterator<Item = usize> + '_ {
    let boundaries = face.loops.iter();
    boundaries
        .flat_map(|boundary| &boundary.edges)
        .map(|usage| usage.edge)
}
