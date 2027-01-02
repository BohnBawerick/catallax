//! A part of a conic, written from its own ends where the numbers of the conic
//! do not say where the part runs.
//!
//! A conic is written by its centre and axes, and a reader finds a part of it
//! from there. Both keep about sixteen digits. When the centre or an axis is
//! far larger than the part, what is left of those digits is less than the part
//! needs. The part itself is a rational curve of the second degree with numbers
//! of its own size ([`ConicArc`]), and a straight line where the file could not
//! tell the two apart.

use super::*;
use catallax_intersect::sharp_corner;
use catallax_shapes::RationalBox;
use catallax_shapes::{ConicArc, RPoint3};

/// An edge curve that is written with the edge.
pub(super) struct Part {
    pub id: Id,
    pub bounds: RationalBox,
    pub error: Rational,
    pub geometry: Option<charts::Geometry>,
}

/// How much of a sum of coordinates a reader loses that computes in binary64.
fn read_error(size: &Rational) -> Rational {
    size.mul_pow2(-52)
}

fn size(bounds: &RationalBox) -> Rational {
    bounds.iter().fold(Rational::zero(), |sum, [low, high]| {
        sum + low.abs().max(high.abs())
    })
}

/// The longest side of a box.
fn longest(bounds: &RationalBox) -> Rational {
    bounds
        .iter()
        .fold(Rational::zero(), |most, [low, high]| most.max(high - low))
}

fn exact(point: &Point) -> Point3 {
    let [x, y, z] = point.xyz.each_ref().map(|n| n.value.clone());
    RPoint3::new(x, y, z).into()
}

impl Exporter<'_> {
    /// The part of a conic an edge runs over, where the conic as written does
    /// not say where that is. `None` where it does, or where the part cannot be
    /// written any better.
    pub(super) fn conic_part(
        &mut self,
        id: EdgeId,
        curve: &Curve,
        written: [&Point; 2],
        capture: bool,
    ) -> Result<Option<Part>, Refusal> {
        let Some(form) = curve.conic.as_deref() else {
            return Ok(None);
        };
        let model = self.model;
        let source = model.edge(id);
        let (Some(start), Some(end)) = (source.start, source.end) else {
            return Ok(None);
        };
        if start == end || self.bands.rings.contains_key(&id) || self.bands.arcs.contains_key(&id) {
            return Ok(None);
        }
        // In the direction the conic runs.
        let same = source.sense == Sense::Same;
        let (from, to) = if same { (start, end) } else { (end, start) };
        let [a, b] = if same {
            written
        } else {
            [written[1], written[0]]
        };
        let bounds = endpoint_bounds(a, b);
        let tolerance = self.options.curve_tolerance.clone();
        // How far off a reader is that follows the conic.
        let followed = match (&curve.bounds, &curve.line_origin) {
            (Some(whole), _) => &curve.error + &read_error(&size(whole)),
            (None, Some(origin)) => {
                let extent = a.extent(origin).max(b.extent(origin));
                let reach = origin
                    .iter()
                    .fold(extent.clone(), |sum, value| sum + value.abs());
                (&curve.error + &(&extent * &curve.aspect)) * Rational::from_i64(2)
                    + read_error(&reach)
            }
            (None, None) => return Ok(None),
        };
        if followed <= tolerance && matches!(form, CurveForm::Circle { .. }) {
            return Ok(None);
        }
        let ends = [from, to].map(|v| model.geom().position(model.vertex(v).point));
        let ends = [&ends[0], &ends[1]];
        let turn = match form {
            CurveForm::Circle { center, normal, .. }
            | CurveForm::Ellipse { center, normal, .. } => Some((center, normal)),
            _ => None,
        };
        let arc = match form {
            CurveForm::Circle {
                center,
                normal,
                radius_sq,
                ref_dir,
            } => ConicArc::ellipse(center, normal, ref_dir, [radius_sq, radius_sq], ends),
            CurveForm::Ellipse {
                center,
                normal,
                major_dir,
                major_sq,
                minor_sq,
            } => ConicArc::ellipse(center, normal, major_dir, [major_sq, minor_sq], ends),
            CurveForm::Hyperbola {
                center,
                normal,
                axis_dir,
                transverse_sq,
                conjugate_sq,
                ..
            } => ConicArc::hyperbola(
                center,
                normal,
                axis_dir,
                [transverse_sq, conjugate_sq],
                ends,
            ),
            CurveForm::Parabola {
                normal,
                axis_dir,
                focal,
                ..
            } => ConicArc::parabola(normal, axis_dir, focal, ends),
            _ => return Ok(None),
        };
        // An arc of more than half a turn has another arc between its ends.
        let short = |dec: &mut Decider| {
            turn.map_or(Ok(true), |(center, normal)| {
                ConicArc::less_than_half(center, normal, ends, dec)
            })
        };
        // From a third of a turn on the corner goes far off, and half a turn has
        // none.
        let one = Rational::one();
        let cornered =
            self.dec.enclose(arc.weight_sq(), &one.mul_pow2(-6))?.lo() >= one.mul_pow2(-2);
        let within = followed.clone().min(tolerance.clone());
        if cornered
            && check_written_line(a, b).is_ok()
            && let Some(bend) = self.straight(&arc, &within, &bounds)?
        {
            if !short(self.dec)? {
                return Ok(None);
            }
            let part = self.straight_part([a, b], &bend, bounds, capture)?;
            return Ok((part.error <= tolerance || followed > tolerance).then_some(part));
        }
        if followed <= tolerance {
            return Ok(None);
        }
        if cornered
            && short(self.dec)?
            && let Some(part) = self.rational_part(&arc, [a, b], bounds.clone(), capture)?
        {
            return Ok(Some(part));
        }
        if followed >= longest(&bounds) {
            return Err(Refusal::new(
                "step.unreadable-curve",
                "the numbers of a written conic do not say where an edge on it runs",
            ));
        }
        Ok(None)
    }

    /// How far a part of a conic leaves its chord, where that is no more than
    /// `within` and the part runs along the chord.
    fn straight(
        &mut self,
        arc: &ConicArc,
        within: &Rational,
        bounds: &RationalBox,
    ) -> Result<Option<Rational>, Refusal> {
        if within.is_zero() {
            return Ok(None);
        }
        let square = within * within;
        // The numbers of a conic close to a line cancel: ask for a width, and
        // not for a number of digits.
        let bend_sq = self.dec.enclose(&arc.bend_sq(), &square.mul_pow2(-4))?.hi();
        if bend_sq > square {
            return Ok(None);
        }
        let chord = longest(bounds);
        let fourth = (&chord * &chord).pow(2).expect("a small power");
        if self
            .dec
            .enclose_sign(&arc.beside_chord(), &fourth.mul_pow2(-8))?
            .lo()
            <= Rational::zero()
        {
            return Ok(None);
        }
        Ok(Some(number::upper(&number::sqrt(&bend_sq), self.dec)?))
    }

    /// The two straight edges of a hyperbola that turns round its corner closer
    /// than the file tells two points apart, as the cut of a cone by a plane
    /// that all but holds its apex ([`sharp_corner`]). `None` for every other edge.
    pub(super) fn corner_edge(
        &mut self,
        id: EdgeId,
        curve: &Curve,
        [start, end]: [&Rc<Vertex>; 2],
        capture: bool,
    ) -> Result<Option<Rc<Edge>>, Refusal> {
        let Some(form @ CurveForm::Hyperbola { .. }) = curve.conic.as_deref() else {
            return Ok(None);
        };
        // A face with curves in its own parameters takes one curve for an edge,
        // and follows the turn there.
        if capture {
            return Ok(None);
        }
        let model = self.model;
        let source = model.edge(id);
        let (Some(from), Some(to)) = (source.start, source.end) else {
            return Ok(None);
        };
        // Other writers of a face take an edge as one curve.
        let plain = model.coedges_of_edge(id).into_iter().all(|coedge| {
            model.owner_of_coedge(coedge).is_some_and(|(_, face)| {
                !self.bands.faces.contains_key(&face)
                    && matches!(
                        model.geom().surface(model.face(face).surface),
                        Surface::Plane(_) | Surface::Cone(_)
                    )
            })
        });
        if from == to || !plain {
            return Ok(None);
        }
        let [a, b] = [from, to].map(|v| model.geom().position(model.vertex(v).point));
        let within = &self.options.curve_tolerance;
        let Some((corner, bend_sq)) = sharp_corner(form, [&a, &b], within, self.dec)? else {
            return Ok(None);
        };
        let corner = number::point(&corner, self.digits(), self.dec)?;
        if [start, end]
            .into_iter()
            .any(|end| check_written_line(&end.point, &corner).is_err())
        {
            return Ok(None);
        }
        let bend = number::upper(&number::sqrt(&bend_sq), self.dec)?;
        self.report.added_vertices += 1;
        self.report.added_edges += 1;
        let corner = self.vertex_point(corner);
        let mut bounds = Some(endpoint_bounds(&start.point, &end.point));
        include_bounds(&mut bounds, &point_bounds(&corner.point));
        let bounds = bounds.expect("the ends");
        let mut halves = Vec::with_capacity(2);
        for [a, b] in [[start, &corner], [&corner, end]] {
            let half = endpoint_bounds(&a.point, &b.point);
            let part = self.straight_part([&a.point, &b.point], &bend, half, false)?;
            self.deviation(&part.error + &self.edge_errors.get(&id).cloned().unwrap_or_default());
            halves.push(self.edge_entity(a.id, b.id, part.id, true));
        }
        Ok(Some(Rc::new(Edge {
            id: halves[0],
            rest: Some(halves[1]),
            bounds,
        })))
    }

    /// The straight line from one written end to the other.
    fn straight_part(
        &mut self,
        [a, b]: [&Point; 2],
        bend: &Rational,
        bounds: RationalBox,
        capture: bool,
    ) -> Result<Part, Refusal> {
        let origin = exact(a);
        let form = CurveForm::Line {
            dir: exact(b).minus(&origin),
            origin,
        };
        let product = self
            .curve_geometry(&form, capture)?
            .expect("a line has a STEP form");
        let line = &product.curve;
        let extent = b.extent(line.line_origin.as_ref().expect("line origin"));
        let error = bend
            + &((&line.error + &(&extent * &line.aspect)) * Rational::from_i64(2)
                + a.error().max(b.error()));
        Ok(Part {
            id: line.id,
            bounds,
            error,
            geometry: product.written.map(|written| {
                charts::Geometry::Analytic(Rc::new(charts::Analytic {
                    written,
                    exact: form,
                }))
            }),
        })
    }

    /// The rational curve of the second degree through the written ends, where
    /// it keeps the tolerance. The corner weighs a half or more.
    fn rational_part(
        &mut self,
        arc: &ConicArc,
        [a, b]: [&Point; 2],
        bounds: RationalBox,
        capture: bool,
    ) -> Result<Option<Part>, Refusal> {
        let corner = number::point(&arc.corner(), self.digits(), self.dec)?;
        let weight = number::real(&arc.weight(), self.digits(), self.dec)?;
        // With a weight of a half and more, a point of the curve moves by less
        // than its corner's change of weight times the way to the corner.
        let way = [a, b]
            .map(|p| corner.extent(&p.xyz.each_ref().map(|n| n.value.clone())) + p.error())
            .into_iter()
            .fold(Rational::zero(), Rational::max);
        let error = a.error().max(b.error()).max(corner.error()) + &weight.error * &way;
        if error > self.options.curve_tolerance {
            return Ok(None);
        }
        let mut all = Some(bounds);
        include_bounds(&mut all, &point_bounds(&corner));
        let points = [a, &corner, b].map(|p| self.point_entity(p));
        let id = self.graph.add_complex(vec![
            ("BOUNDED_CURVE", vec![]),
            (
                "B_SPLINE_CURVE",
                vec![
                    text("2"),
                    refs(points),
                    text(".UNSPECIFIED."),
                    boolean(false),
                    boolean(false),
                ],
            ),
            (
                "B_SPLINE_CURVE_WITH_KNOTS",
                vec![text("(3,3)"), text("(0.,1.)"), text(".UNSPECIFIED.")],
            ),
            ("CURVE", vec![]),
            ("GEOMETRIC_REPRESENTATION_ITEM", vec![]),
            (
                "RATIONAL_B_SPLINE_CURVE",
                vec![text(format!("(1.,{},1.)", weight.text))],
            ),
            ("REPRESENTATION_ITEM", vec![text("''")]),
        ]);
        // Bezier controls as powers of the parameter.
        let powers = |[p, q, r]: [&Rational; 3]| {
            let first = (q - p) * Rational::from_i64(2);
            [p.clone(), first.clone(), &(r - p) - &first]
        };
        let one = Rational::one();
        let weights = powers([&one, &weight.value, &one]);
        let columns: [[Rational; 3]; 3] = std::array::from_fn(|i| {
            powers([
                &a.xyz[i].value,
                &(&corner.xyz[i].value * &weight.value),
                &b.xyz[i].value,
            ])
        });
        let span = crate::pcurve::Curve::Rational {
            points: (0..3)
                .map(|k| columns.each_ref().map(|column| column[k].clone()))
                .collect(),
            weights: weights.to_vec(),
            range: [Rational::zero(), one],
        };
        Ok(Some(Part {
            id,
            bounds: all.expect("the ends"),
            error,
            geometry: capture.then(|| charts::Geometry::Exact(vec![span])),
        }))
    }
}
