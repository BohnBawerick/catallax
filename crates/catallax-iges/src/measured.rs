//! Edges that are known within a tolerance, and their paths on curved faces.
//!
//! Such an edge has the part of its curve it covers and a path on every curved face
//! it bounds, and both are written: a reader that has to find a path itself takes the
//! wrong side of a seam, or of a pole. The numbers are binary64 and are written as they
//! are. How far they lie from the part is not established.

use catallax_numbers::{Rational, Real};
use catallax_shapes::binary64::vector::{V, along, dot, length, sub};
use catallax_shapes::binary64::{Conic, CurveForm, Frame, Round, SurfaceForm};
use catallax_shapes::{ChartedSurface, Cone, Curve, Surface};
use catallax_topology::{CoedgeId, EdgeId, Face, Loop, TracePath, VertexId};

use super::{Exporter, IgesError, Value, ex, lengths, text};

/// How the parameters of a surface become those of IGES: degrees for angles, and the
/// way along the slant of a cone. A ring's first parameter there is the angle round its
/// tube, and the second the angle round its axis, backwards (IGES 5.3, entity 198).
pub(super) enum Chart {
    /// The face is written with no paths.
    Bare,
    Cylinder,
    /// Written from this far up from its tip.
    Cone {
        height: f64,
        slant: f64,
    },
    Sphere,
    Torus,
    Spline,
}

impl Chart {
    fn place(&self, [u, v]: [f64; 2]) -> [f64; 2] {
        let turn = 1f64.to_degrees();
        match self {
            Self::Bare | Self::Spline => [u, v],
            Self::Cylinder => [u * turn, v],
            Self::Cone { height, slant } => [u * turn, (v - height) * slant],
            Self::Sphere => [u * turn, v * turn],
            Self::Torus => [v * turn, 360.0 - u * turn],
        }
    }
    fn written(&self, [u, v]: [f64; 2]) -> Result<[Value; 2], IgesError> {
        Ok([
            plain(u)?,
            match self {
                Self::Cylinder | Self::Cone { .. } => Value::Length(ex::shortest(v)?),
                _ => plain(v)?,
            },
        ])
    }
}

fn plain(x: f64) -> Result<Value, IgesError> {
    Ok(text(ex::decimal(&ex::shortest(x)?)?))
}

fn shortest([x, y, z]: V) -> Result<[Rational; 3], IgesError> {
    Ok([ex::shortest(x)?, ex::shortest(y)?, ex::shortest(z)?])
}

const NO_PATH: IgesError = IgesError::UnrepresentableDefinition(
    "an edge on a curved face has no path in the face's parameters",
);

impl Exporter<'_> {
    pub(super) fn is_measured(&self, face: &Face) -> bool {
        self.uses(face)
            .iter()
            .any(|c| self.edge_tolerance(self.model.coedge(*c).edge) > 0.0)
    }

    fn uses(&self, face: &Face) -> Vec<CoedgeId> {
        let mut uses = Vec::new();
        for lp in &face.loops {
            if let Loop::Coedges(own) = self.model.loop_(*lp) {
                uses.extend(own);
            }
        }
        uses
    }

    fn edge_tolerance(&self, edge: EdgeId) -> f64 {
        if self.pathless.contains(&edge) {
            return 0.0;
        }
        let tolerance = &self.model.edge(edge).tolerance;
        tolerance.as_ref().map_or(0.0, |t| t.mm().to_f64_nearest())
    }

    /// The surface of a face with measured edges, and how its parameters are written.
    pub(super) fn chart(&mut self, face: &Face) -> Result<(usize, Chart), IgesError> {
        let chart = match self.model.geom().surface(face.surface) {
            Surface::Cone(cone) => {
                let cone = cone.clone();
                return self.near_cone(face, &cone);
            }
            Surface::Plane(_) => Chart::Bare,
            Surface::Cylinder(_) => Chart::Cylinder,
            Surface::Sphere(_) => Chart::Sphere,
            Surface::Torus(_) => Chart::Torus,
            Surface::BSpline(_) | Surface::Charted(ChartedSurface::Spline(_)) => Chart::Spline,
            other => return Err(IgesError::UnsupportedSurface(other.kind())),
        };
        Ok((self.surface(face.surface)?, chart))
    }

    /// A cone from the height of the face's lowest corner: its tip can be so far from the
    /// face that a reader loses the face's last digits. The half angle is a binary64
    /// number.
    ///
    /// A face that goes up to the tip has no paths. No path ends for sure where such
    /// an edge does, and every reader knows the tip.
    fn near_cone(&mut self, face: &Face, cone: &Cone) -> Result<(usize, Chart), IgesError> {
        let (tip, axis, slope) = self.cone_form(face)?;
        let bare = self.reaches_tip(face)?;
        let mut height = 0.0;
        if !bare {
            let mut least = f64::INFINITY;
            for c in self.uses(face) {
                for v in self.ends(self.model.coedge(c).edge) {
                    least = least.min(dot(sub(self.place_of(v)?, tip), axis));
                }
            }
            height = if least.is_finite() {
                least.max(0.0)
            } else {
                0.0
            };
        }
        let up = ex::shortest(height)?;
        let (apex, axis) = (self.origin(&cone.apex)?, shortest(axis)?);
        let mut from = [Rational::zero(), Rational::zero(), Rational::zero()];
        for i in 0..3 {
            from[i] = self.shorter(&(&apex[i] + &(&axis[i] * &up)))?;
        }
        let radius = self.number(&cone.slope)?;
        let radius = self.shorter(&(&radius * &up))?;
        self.reach = self.reach.clone().max(ex::bound(&from));
        let mut point = lengths(from);
        point.push(0usize.into());
        let point = self.graph.add(116, 0, point);
        let axis = self.direction(&cone.axis)?;
        let reference = self.direction(&cone.ref_dir)?;
        let entity = self.graph.add(
            194,
            1,
            vec![
                point.into(),
                axis.into(),
                Value::Length(radius),
                plain(slope.atan().to_degrees())?,
                reference.into(),
            ],
        );
        let slant = 1f64.hypot(slope);
        let chart = if bare {
            Chart::Bare
        } else {
            Chart::Cone { height, slant }
        };
        Ok((entity, chart))
    }

    /// A length as a readable decimal.
    fn shorter(&mut self, length: &Rational) -> Result<Rational, IgesError> {
        let (length, error) = ex::terminating(length)?;
        self.rounding = self.rounding.clone().max(error);
        Ok(length)
    }

    /// The tip, the unit axis and the slope of a cone face.
    fn cone_form(&mut self, face: &Face) -> Result<(V, V, f64), IgesError> {
        match self.model.geom().surface_form(face.surface, self.dec)? {
            SurfaceForm::Round(Frame { o, z, .. }, Round::Cone { slope, .. }) => {
                Ok((*o, *z, *slope))
            }
            _ => unreachable!("a cone's form is a cone"),
        }
    }

    /// Whether a face lies on a cone and has its tip as a corner, as near as those are
    /// known.
    fn reaches_tip(&mut self, face: &Face) -> Result<bool, IgesError> {
        if !matches!(self.model.geom().surface(face.surface), Surface::Cone(_)) {
            return Ok(false);
        }
        let (tip, _, _) = self.cone_form(face)?;
        let mut corners = Vec::new();
        for lp in &face.loops {
            match self.model.loop_(*lp) {
                Loop::Vertex(v) => corners.push((*v, 0.0)),
                Loop::Coedges(uses) => {
                    for c in uses {
                        let edge = self.model.coedge(*c).edge;
                        let off = self.edge_tolerance(edge);
                        corners.extend(self.ends(edge).map(|v| (v, off)));
                    }
                }
            }
        }
        let own = (face.tolerance.as_ref()).map_or(0.0, |t| t.mm().to_f64_nearest());
        for (v, off) in corners {
            let known =
                (self.model.vertex(v).tolerance.as_ref()).map_or(0.0, |t| t.mm().to_f64_nearest());
            if length(sub(self.place_of(v)?, tip)) <= 1e-6 + 2.0 * (known + off + own) {
                return Ok(true);
            }
        }
        Ok(false)
    }

    fn ends(&self, edge: EdgeId) -> impl Iterator<Item = VertexId> + use<> {
        let edge = self.model.edge(edge);
        edge.start.into_iter().chain(edge.end)
    }

    fn place_of(&mut self, v: VertexId) -> Result<V, IgesError> {
        let point = self.model.geom().position(self.model.vertex(v).point);
        Ok(self.position(&point)?.map(|x| x.to_f64_nearest()))
    }

    /// Where a measured edge with no vertex gets one.
    pub(super) fn measured_start(&mut self, id: EdgeId) -> Result<[Rational; 3], IgesError> {
        let [from, _] = self.range(id)?;
        shortest(self.form(id)?.point(from))
    }

    fn range(&self, id: EdgeId) -> Result<[f64; 2], IgesError> {
        let range = self.model.edge_range(id).ok_or(NO_PATH)?;
        Ok([range[0].to_f64_nearest(), range[1].to_f64_nearest()])
    }

    fn form(&mut self, id: EdgeId) -> Result<&CurveForm, IgesError> {
        let curve = self.model.edge(id).curve;
        let form = self.model.geom().curve_form(curve, self.dec)?;
        form.ok_or_else(|| IgesError::UnsupportedCurve(self.model.geom().curve(curve).kind()))
    }

    /// The part of its curve that a measured edge covers.
    pub(super) fn measured_curve(&mut self, id: EdgeId, closed: bool) -> Result<usize, IgesError> {
        let [from, to] = self.range(id)?;
        if let Curve::BSpline(c) = self.model.geom().curve(self.model.edge(id).curve) {
            let c = c.clone();
            return self.spline_curve(&c, &[ex::shortest(from)?, ex::shortest(to)?], closed);
        }
        match self.form(id)?.clone() {
            // A plain line of IGES runs over its own length, and has no range to share
            // with a path. On a curved face it is a spline of two points, which has.
            CurveForm::Line(o, d) => {
                let ends = [from, to].map(|t| along(o, d, t));
                let mut values = Vec::new();
                for end in ends {
                    values.extend(lengths(shortest(end)?));
                }
                if self.bare(id)? {
                    return Ok(self.graph.add(110, 0, values));
                }
                let mut row: Vec<Value> = [1, 1, 0, 0, 1, 0].map(text).into();
                for x in [from, from, to, to, 1.0, 1.0] {
                    row.push(plain(x)?);
                }
                row.extend(values);
                row.extend([plain(from)?, plain(to)?, text(0), text(0), text(0)]);
                Ok(self.graph.add(126, 0, row))
            }
            CurveForm::Conic(frame, Conic::Ellipse([radius, _])) => {
                self.measured_arc(&frame, radius, [from, to], closed)
            }
            _ => unreachable!("only lines, circles and splines get here"),
        }
    }

    /// Whether every face an edge is on is written with no paths.
    fn bare(&mut self, edge: EdgeId) -> Result<bool, IgesError> {
        for c in self.model.coedges_of_edge(edge) {
            let Some((_, face)) = self.model.owner_of_coedge(c) else {
                continue;
            };
            let face = self.model.face(face).clone();
            let plane = matches!(self.model.geom().surface(face.surface), Surface::Plane(_));
            if !plane && !self.reaches_tip(&face)? {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// An arc that starts on its own reference direction, so that its start gives the
    /// radius as it is.
    fn measured_arc(
        &mut self,
        f: &Frame,
        radius: f64,
        [from, to]: [f64; 2],
        closed: bool,
    ) -> Result<usize, IgesError> {
        let (s, c) = from.sin_cos();
        let mut rows = Vec::with_capacity(12);
        for i in 0..3 {
            let (x, y) = (f.x[i], f.y[i]);
            rows.extend([
                plain(c * x + s * y)?,
                plain(c * y - s * x)?,
                plain(f.z[i])?,
                Value::Length(ex::shortest(f.o[i])?),
            ]);
        }
        let reach = ex::bound(&shortest(f.o)?) + &Rational::from_i64(3) * &ex::shortest(radius)?;
        self.bound = self.bound.clone().max(reach);
        let placed = self.graph.add(124, 0, rows);
        let end = if closed {
            [radius, 0.0]
        } else {
            let (s, c) = (to - from).sin_cos();
            [radius * c, radius * s]
        };
        let mut row = Vec::with_capacity(7);
        for x in [0.0, 0.0, 0.0, radius, 0.0, end[0], end[1]] {
            row.push(Value::Length(ex::shortest(x)?));
        }
        let id = self.graph.add(100, 0, row);
        self.graph.entities[(id - 1) / 2].transform = placed;
        Ok(id)
    }

    /// The last fields of a use: how many paths it has, and the path with whether it
    /// keeps to one parameter. A path runs the way its loop does, backwards over the
    /// edge's range where that is against the edge's curve (IGES 5.3, entity 508). A
    /// reader finds that out by itself on an edge with two ends, and cannot on a closed
    /// one.
    pub(super) fn path(
        &mut self,
        coedge: CoedgeId,
        chart: &Chart,
        forward: bool,
    ) -> Result<Vec<Value>, IgesError> {
        if matches!(chart, Chart::Bare) {
            return Ok(vec![0usize.into()]);
        }
        let id = self.model.coedge(coedge).edge;
        let range = self.range(id)?;
        // An arc is written from its own start, and so is its path.
        let start = match self.model.geom().curve(self.model.edge(id).curve) {
            Curve::Circle(_) => range[0],
            _ => 0.0,
        };
        let [from, to] = range.map(|t| t - start);
        let trace = self.model.trace(coedge).ok_or(NO_PATH)?;
        let (degree, mut knots, mut weights, mut places) = match &trace.path {
            TracePath::Straight(ends) => {
                let ends = ends.each_ref();
                let places = ends.map(|end| [end[0].to_f64_nearest(), end[1].to_f64_nearest()]);
                (1, vec![from, from, to, to], vec![1.0; 2], places.to_vec())
            }
            TracePath::Curve(c) => {
                let mut value = |x: &Real| -> Result<f64, IgesError> {
                    Ok(ex::rational(x, self.dec)?.to_f64_nearest())
                };
                let knots = c.knots().iter().map(|t| t.to_f64_nearest() - start);
                let weights = c.weights().map(&mut value).collect::<Result<Vec<_>, _>>()?;
                let places = c
                    .controls()
                    .map(|p| Ok([value(&p.x)?, value(&p.y)?]))
                    .collect::<Result<Vec<_>, IgesError>>()?;
                (c.degree(), knots.collect(), weights, places)
            }
        };
        for place in &mut places {
            *place = chart.place(*place);
        }
        if !forward {
            places.reverse();
            weights.reverse();
            knots.reverse();
            for knot in &mut knots {
                *knot = from + (to - *knot);
            }
        }
        let polynomial = weights.iter().all(|w| w.total_cmp(&weights[0]).is_eq());
        let mut row: Vec<Value> = vec![
            (places.len() - 1).into(),
            degree.into(),
            1usize.into(),
            0usize.into(),
            usize::from(polynomial).into(),
            0usize.into(),
        ];
        for x in knots.into_iter().chain(weights) {
            row.push(plain(x)?);
        }
        let along = (0..2).any(|i| {
            let same = |p: &[f64; 2]| p[i].total_cmp(&places[0][i]).is_eq();
            places.iter().all(same)
        });
        for place in places {
            row.extend(chart.written(place)?);
            row.push(text(0));
        }
        row.extend([plain(from)?, plain(to)?, text(0), text(0), text(1)]);
        let path = self.graph.add(126, 0, row);
        Ok(vec![1usize.into(), usize::from(along).into(), path.into()])
    }
}
