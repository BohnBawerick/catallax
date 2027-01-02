//! Numerical single-edge fillets between retained spline faces.
//!
//! The source and every continuation remain numerical bodies. The fitted
//! carrier, support pcurves and cap curves carry sampled checks, not exact
//! incidence or a whole-body approximation bound.

use std::collections::{BTreeMap, BTreeSet};

use catallax_numbers::{Ball, Decider, Rational, Real, Refusal, Sign};
use catallax_shapes::{
    BSplineCurve, Curve, NumericalFilletSpine, NumericalSplineFillet, Point3, RationalAtlas,
    SplineSupport, Surface,
};
use catallax_topology::{BodyEdit, EdgeUse, Sense, UseCopy, UseEnds, numerical::CopyTag};

#[path = "fillet_rolling_body.rs"]
pub(crate) mod body;
#[path = "fillet_rolling_corner_body.rs"]
pub(crate) mod corner_body;
#[path = "fillet_native.rs"]
pub(crate) mod native;
#[path = "fillet_rolling_ring.rs"]
pub(crate) mod ring;
#[path = "fillet_rolling.rs"]
pub(crate) mod rolling;
#[path = "fillet_numerical_vertex.rs"]
pub(crate) mod vertex;
#[path = "fillet_rolling_vertex_body.rs"]
pub(crate) mod vertex_body;

fn bad(detail: impl Into<String>) -> Refusal {
    Refusal::new("fillet.numerical-body", detail)
}
fn q(n: i64) -> Rational {
    Rational::from_i64(n)
}
fn flip(s: Sense) -> Sense {
    if s == Sense::Same {
        Sense::Reversed
    } else {
        Sense::Same
    }
}
fn scalar(value: &Real, dec: &Decider) -> Result<Rational, Refusal> {
    Ok(dec.enclose_at(value, 128)?.mid())
}
fn rational(value: f64) -> Result<Rational, Refusal> {
    Rational::from_f64_exact(value).ok_or_else(|| bad("non-finite numerical fillet parameter"))
}
fn point_at(curve: &Curve, t: &Rational, dec: &Decider) -> Result<[Rational; 3], Refusal> {
    match curve {
        Curve::BSpline(curve) => Ok(curve.evaluate_box([t, t], 128, dec)?.map(|v| v.mid())),
        Curve::Line(line) => {
            let p = line
                .origin
                .plus(&line.dir.scaled(&Real::from_rational(t.clone())));
            Ok([scalar(&p.x, dec)?, scalar(&p.y, dec)?, scalar(&p.z, dec)?])
        }
        Curve::Circle(_) | Curve::Ellipse(_) => Ok(curve
            .evaluate(&Ball::from_rational(t, 128), dec)?
            .ok_or_else(|| bad("a conic border has no chart"))?
            .map(|v| v.mid())),
        _ => Err(bad(
            "a numerical spline fillet needs native line, conic or spline border curves",
        )),
    }
}
fn uv_at(curve: &BSplineCurve, t: &Rational, dec: &Decider) -> Result<[Rational; 2], Refusal> {
    let p = curve.evaluate_box([t, t], 128, dec)?;
    Ok([p[0].mid(), p[1].mid()])
}
fn point3([x, y, z]: [Rational; 3]) -> Point3 {
    Point3::new(x.into(), y.into(), z.into())
}

fn nearest_turn(angle: &Rational, near: &Rational) -> Rational {
    let turns = ((near - angle).to_f64_nearest() / std::f64::consts::TAU).round() as i64;
    Ball::pi(128).mid().mul_pow2(1) * Rational::from_i64(turns)
}

fn plane_uv(surface: &Surface, p: &[Rational; 3], dec: &Decider) -> Result<[Rational; 2], Refusal> {
    let p = p.each_ref().map(|v| Ball::from_rational(v, 128));
    Ok(surface
        .parameters_of(&p, dec)?
        .ok_or_else(|| bad("end-plane parameters are unresolved"))?
        .map(|v| v.mid()))
}
fn atlas(surface: &Surface, dec: &mut Decider) -> Result<RationalAtlas, Refusal> {
    match surface {
        Surface::BSpline(SplineSupport::RationalAtlas(atlas)) => Ok(atlas.clone()),
        Surface::BSpline(SplineSupport::RationalPatch(patch)) => {
            let patch = patch.extended(patch.domain().clone(), dec)?;
            let [atlas] = <[_; 1]>::try_from(RationalAtlas::partition(
                patch.carrier().clone(),
                [false, false],
                dec,
            )?)
            .map_err(|_| bad("a spline fillet support must be one connected logical face"))?;
            Ok(atlas)
        }
        _ => Err(bad(
            "the selected edge must join two retained rational spline faces",
        )),
    }
}
fn plane(surface: &Surface, dec: &Decider) -> Result<([Rational; 3], Rational), Refusal> {
    let Surface::Plane(plane) = surface else {
        return Err(bad("this spline fillet requires planar end faces"));
    };
    let normal = [
        scalar(&plane.normal.x, dec)?,
        scalar(&plane.normal.y, dec)?,
        scalar(&plane.normal.z, dec)?,
    ];
    let origin = [
        scalar(&plane.origin.x, dec)?,
        scalar(&plane.origin.y, dec)?,
        scalar(&plane.origin.z, dec)?,
    ];
    let offset = (0..3).fold(q(0), |sum, i| sum + &normal[i] * &origin[i]);
    Ok((normal, offset))
}
/// The vertices of an edge, the way a use of it runs.
fn walked(edit: &BodyEdit, edge: usize, sense: Sense) -> [usize; 2] {
    let [start, end] = edit.edge_ends(edge);
    if sense == Sense::Same {
        [start, end]
    } else {
        [end, start]
    }
}
/// The ends of a use, the way its edge runs.
fn coedge_uv(own: &Placed) -> UseEnds {
    let [start, end] = own.ends.clone();
    if own.used.sense == Sense::Same {
        [start, end]
    } else {
        [end, start]
    }
}

/// A use of an edge with the places where it starts and ends on its face.
#[derive(Clone, Debug)]
struct Placed {
    used: EdgeUse,
    ends: UseEnds,
}

impl Placed {
    /// A use with a copy of its own, or on a plane with its edge's foot.
    fn new(edge: usize, sense: Sense, ends: UseEnds, copy: Option<BSplineCurve>) -> Self {
        let copy = copy.map_or(UseCopy::Foot, UseCopy::Curve);
        Self {
            used: EdgeUse::new(edge, sense, copy),
            ends,
        }
    }

    fn curve(&self) -> Option<&BSplineCurve> {
        match &self.used.copy {
            UseCopy::Curve(curve) => Some(curve),
            _ => None,
        }
    }

    /// Moves one end. A straight copy goes along.
    fn set_end(&mut self, end: usize, uv: [Rational; 2]) {
        self.ends[end] = uv;
        if let UseCopy::Straight(ends) = &mut self.used.copy {
            ends.clone_from(&self.ends);
        }
    }
}

/// An edge that goes into a gap in the boundaries of a face, and its copy there where the
/// face is not flat.
struct Closing {
    face: usize,
    edge: usize,
    copy: Option<BSplineCurve>,
}

/// A body while a round is cut into it: the edit, and the uses of each of its faces with
/// their ends. The uses are given to the edit at the end.
#[derive(Clone, Debug)]
struct Cut {
    edit: BodyEdit,
    uses: Vec<Vec<Vec<Placed>>>,
}

impl Cut {
    /// A round moves ends and replaces uses on the faces it touches, and it
    /// does not show for each earlier derived copy that its rule still holds.
    /// So none is said to be derived, and all are measured.
    fn of(edit: &BodyEdit, dec: &Decider) -> Result<Self, Refusal> {
        let mut uses = Vec::with_capacity(edit.faces().len());
        for face in 0..edit.faces().len() {
            let rows = edit.uses(face)?.into_iter().map(|row| {
                row.into_iter()
                    .map(|mut used| {
                        used.tag = CopyTag::Independent;
                        let ends = edit.use_ends(edit.surface(face), &used, dec)?;
                        Ok(Placed { used, ends })
                    })
                    .collect()
            });
            uses.push(rows.collect::<Result<Vec<Vec<_>>, Refusal>>()?);
        }
        Ok(Self {
            edit: edit.clone(),
            uses,
        })
    }

    /// The face with this name.
    fn face(&self, key: &str) -> Option<usize> {
        (0..self.edit.faces().len()).find(|face| self.edit.face_key(*face) == key)
    }

    /// The edge with this name.
    fn edge(&self, key: &str) -> Option<usize> {
        (0..self.edit.edges().len()).find(|edge| self.edit.edge_key(*edge) == key)
    }

    /// The one place where a face uses an edge, by boundary and use.
    fn occurrence(&self, face: usize, edge: usize) -> Result<[usize; 2], Refusal> {
        let rows = self.uses[face].iter().enumerate();
        let found: Vec<_> = rows
            .flat_map(|(row, uses)| uses.iter().enumerate().map(move |(at, own)| (row, at, own)))
            .filter(|(.., own)| own.used.edge == edge)
            .map(|(row, at, _)| [row, at])
            .collect();
        let [found] = <[_; 1]>::try_from(found)
            .map_err(|_| bad("a support does not use the selected edge exactly once"))?;
        Ok(found)
    }

    /// Ends an edge at another vertex, `parameter` along its curve, and every use of it
    /// there. Each use is told to `moved` with the place it ends at now.
    fn end_at(
        &mut self,
        [edge, slot]: [usize; 2],
        vertex: usize,
        parameter: &Rational,
        mut moved: impl FnMut(usize, &[Rational; 2]),
        dec: &Decider,
    ) -> Result<(), Refusal> {
        let [start, end] = self.edit.parameters(edge);
        let share = (parameter - start) / (end - start);
        self.edit.move_end(edge, slot, vertex, parameter.clone())?;
        let at = self.edit.position(vertex)?;
        for (face, rows) in self.uses.iter_mut().enumerate() {
            for own in rows
                .iter_mut()
                .flatten()
                .filter(|own| own.used.edge == edge)
            {
                let uv = match &own.used.copy {
                    UseCopy::Curve(curve) => uv_at(curve, parameter, dec)?,
                    UseCopy::Straight(_) => {
                        let [start, end] = coedge_uv(own);
                        std::array::from_fn(|i| &start[i] + &(&share * &(&end[i] - &start[i])))
                    }
                    UseCopy::Foot => plane_uv(self.edit.surface(face), &at, dec)?,
                };
                moved(face, &uv);
                let end = if own.used.sense == Sense::Same {
                    slot
                } else {
                    1 - slot
                };
                own.set_end(end, uv);
            }
        }
        Ok(())
    }

    fn flat(&self, face: usize) -> bool {
        matches!(self.edit.surface(face), Surface::Plane(_))
    }

    /// Puts edges into the gaps that the boundaries of faces have where two edges were
    /// cut back. `places` says where the ends of an edge are on a face that is not flat.
    fn close(
        &mut self,
        closings: Vec<Closing>,
        places: &Parameters,
        dec: &mut Decider,
    ) -> Result<(), Refusal> {
        let faces: BTreeSet<usize> = closings.iter().map(|closing| closing.face).collect();
        for face in faces {
            let mut open = Vec::new();
            for closing in closings.iter().filter(|closing| closing.face == face) {
                let ends = self.edit.edge_ends(closing.edge);
                let copy = match &closing.copy {
                    Some(copy) => {
                        let places = ends.map(|vertex| places[&(face, vertex)].clone());
                        Some(constrained_rail(copy, &[q(0), q(1)], &places, None, dec)?.0)
                    }
                    None => None,
                };
                open.push((closing.edge, ends, copy));
            }
            self.close_face(face, open)?;
        }
        Ok(())
    }

    fn close_face(
        &mut self,
        face: usize,
        mut open: Vec<(usize, [usize; 2], Option<BSplineCurve>)>,
    ) -> Result<(), Refusal> {
        for row in &mut self.uses[face] {
            let first = row
                .first()
                .ok_or_else(|| bad("a neighbour boundary is empty"))?;
            let first_uv = first.ends[0].clone();
            let first_vertex = walked(&self.edit, first.used.edge, first.used.sense)[0];
            let mut closed = Vec::with_capacity(row.len() + 1);
            let mut uses = std::mem::take(row).into_iter().peekable();
            while let Some(own) = uses.next() {
                catallax_numbers::tick();
                let from = walked(&self.edit, own.used.edge, own.used.sense)[1];
                let (to, next_uv) = match uses.peek() {
                    Some(next) => (
                        walked(&self.edit, next.used.edge, next.used.sense)[0],
                        next.ends[0].clone(),
                    ),
                    None => (first_vertex, first_uv.clone()),
                };
                let from_uv = own.ends[1].clone();
                closed.push(own);
                if from == to {
                    continue;
                }
                let found = open
                    .iter()
                    .position(|(_, ends, _)| *ends == [from, to] || *ends == [to, from])
                    .ok_or_else(|| {
                        bad("a neighbour's boundary has a gap unrelated to the round")
                    })?;
                let (edge, ends, copy) = open.swap_remove(found);
                let sense = if ends == [from, to] {
                    Sense::Same
                } else {
                    Sense::Reversed
                };
                closed.push(Placed::new(edge, sense, [from_uv, next_uv], copy));
            }
            *row = closed;
        }
        if open.is_empty() {
            Ok(())
        } else {
            Err(bad(
                "the end of a round found no gap in its neighbouring face",
            ))
        }
    }

    /// Adds a face of the round. The caller says which step it comes from.
    fn add_face(
        &mut self,
        key: &str,
        surface: Surface,
        sense: Sense,
        boundary: Vec<Placed>,
    ) -> Result<(), Refusal> {
        let row: Vec<_> = boundary.iter().map(|own| own.used.clone()).collect();
        self.edit
            .add_face(key, surface, sense, &[row], Vec::new())?;
        self.uses.push(vec![boundary]);
        Ok(())
    }

    /// The body with the uses as they are now.
    fn finish(mut self) -> Result<BodyEdit, Refusal> {
        for (face, rows) in self.uses.into_iter().enumerate() {
            let rows: Vec<Vec<_>> = rows
                .into_iter()
                .map(|row| row.into_iter().map(|own| own.used).collect())
                .collect();
            self.edit.set_uses(face, &rows)?;
        }
        Ok(self.edit)
    }
}
fn along(uv: &[[Rational; 2]; 2]) -> Result<usize, Refusal> {
    let changes = [(&uv[1][0] - &uv[0][0]).abs(), (&uv[1][1] - &uv[0][1]).abs()];
    if changes.iter().all(|v| v.sign() == Sign::Zero) {
        return Err(bad("selected spline edge has no nonempty parameter graph"));
    }
    Ok(usize::from(changes[1] >= changes[0]))
}
fn directions(
    atlas: &RationalAtlas,
    own: &Placed,
    sense: Sense,
    tolerance: &Rational,
    dec: &mut Decider,
) -> Result<[[f64; 3]; 2], Refusal> {
    let at = [
        (&own.ends[0][0] + &own.ends[1][0]).mul_pow2(-1),
        (&own.ends[0][1] + &own.ends[1][1]).mul_pow2(-1),
    ];
    // The full tensor source can include a sharp neighboring logical face.
    // Its derivative hull is not either face's one-sided normal.
    let chart = atlas
        .charts()
        .iter()
        .find(|chart| {
            (0..2).all(|axis| {
                at[axis] >= chart.patch().domain()[axis][0]
                    && at[axis] <= chart.patch().domain()[axis][1]
            })
        })
        .ok_or_else(|| bad("selected edge has no retained support chart"))?;
    let at_real = at
        .each_ref()
        .map(|value| Real::from_rational(value.clone()));
    let partials = chart
        .patch()
        .derivatives_at(&at_real, dec)?
        .map(|value| [value.x.to_f64(), value.y.to_f64(), value.z.to_f64()]);
    let [du, dv] = partials;
    let point = chart.patch().point_at(&at_real, dec)?;
    let free = 1 - along(&coedge_uv(own))?;
    let bounds = domain(atlas);
    let low = (&at[free] - &bounds[free][0]).abs() <= (&at[free] - &bounds[free][1]).abs();
    let mut border = at.clone();
    border[free] = bounds[free][usize::from(!low)].clone();
    let border_real = border
        .each_ref()
        .map(|value| Real::from_rational(value.clone()));
    let border_point = chart.patch().point_at(&border_real, dec)?;
    let differences = [
        &point.x - &border_point.x,
        &point.y - &border_point.y,
        &point.z - &border_point.z,
    ];
    let mut miss = q(0);
    for difference in &differences {
        let gap = dec.enclose_at(difference, 128)?;
        miss = miss + gap.lo().abs().max(gap.hi().abs());
    }
    if miss > *tolerance {
        return Err(bad(
            "selected edge is not on a support border within the source tolerance",
        ));
    }
    let inward_parameter = if low { 1.0 } else { -1.0 };
    let sign = if sense == Sense::Same { 1.0 } else { -1.0 };
    let into = partials[free].map(|value| inward_parameter * value);
    let outward = [
        sign * (du[1] * dv[2] - du[2] * dv[1]),
        sign * (du[2] * dv[0] - du[0] * dv[2]),
        sign * (du[0] * dv[1] - du[1] * dv[0]),
    ];
    dec.charge_work(64)?;
    Ok([into, outward])
}

/// The one other face at a vertex where two faces meet.
fn end_face(cut: &Cut, vertex: usize, sides: [usize; 2]) -> Result<usize, Refusal> {
    let others: Vec<_> = (0..cut.uses.len())
        .filter(|face| {
            let mut uses = cut.uses[*face].iter().flatten();
            !sides.contains(face)
                && uses.any(|own| cut.edit.edge_ends(own.used.edge).contains(&vertex))
        })
        .collect();
    let [face] = <[_; 1]>::try_from(others)
        .map_err(|_| bad("a spline fillet end must meet exactly one other face"))?;
    Ok(face)
}
/// The other edge of a face at a vertex of one of its edges.
fn neighbour(cut: &Cut, face: usize, edge: usize, vertex: usize) -> Result<usize, Refusal> {
    let uses = cut.uses[face].iter().flatten().map(|own| own.used.edge);
    let found: Vec<_> = uses
        .filter(|own| *own != edge && cut.edit.edge_ends(*own).contains(&vertex))
        .collect();
    let [edge] = <[_; 1]>::try_from(found)
        .map_err(|_| bad("a spline fillet end needs one adjacent border edge per side"))?;
    Ok(edge)
}
fn project(
    edit: &BodyEdit,
    edge: usize,
    point: &[Rational; 3],
    tolerance: &Rational,
    dec: &mut Decider,
) -> Result<Rational, Refusal> {
    let bounds = edit.parameters(edge).map(Clone::clone);
    project_with_bounds(edit.curve(edge), point, bounds, tolerance, dec)
}

fn project_with_bounds(
    curve: &Curve,
    point: &[Rational; 3],
    mut bounds: [Rational; 2],
    tolerance: &Rational,
    dec: &mut Decider,
) -> Result<Rational, Refusal> {
    bounds.sort();
    let target = point.each_ref().map(Rational::to_f64_nearest);
    let (mut lo, mut hi) = (bounds[0].to_f64_nearest(), bounds[1].to_f64_nearest());
    let mut t = 0.5 * (lo + hi);
    for _ in 0..48 {
        dec.check_deadline()?;
        let at = rational(t)?;
        let (value, tangent) = match curve {
            Curve::BSpline(spline) => {
                let jet = spline.jet_box([&at, &at], 64, dec)?;
                (
                    jet.value.map(|v| v.mid().to_f64_nearest()),
                    jet.first.map(|v| v.mid().to_f64_nearest()),
                )
            }
            Curve::Line(line) => (
                point_at(curve, &at, dec)?.map(|v| v.to_f64_nearest()),
                [
                    line.dir.x.to_f64(),
                    line.dir.y.to_f64(),
                    line.dir.z.to_f64(),
                ],
            ),
            Curve::Circle(_) | Curve::Ellipse(_) => {
                let step = 1e-7 * t.abs().max(1.0);
                let near = |offset: f64| -> Result<[f64; 3], Refusal> {
                    Ok(point_at(curve, &rational(t + offset)?, dec)?.map(|v| v.to_f64_nearest()))
                };
                let (ahead, behind) = (near(step)?, near(-step)?);
                (
                    near(0.0)?,
                    std::array::from_fn(|i| (ahead[i] - behind[i]) / (2.0 * step)),
                )
            }
            _ => {
                return Err(bad("a fillet border is not a native line, conic or spline"));
            }
        };
        dec.charge_work(32)?;
        let squared = tangent.iter().map(|v| v * v).sum::<f64>();
        if !squared.is_finite() || squared <= f64::MIN_POSITIVE {
            return Err(bad("a fillet border has a singular tangent"));
        }
        let gradient = (0..3)
            .map(|i| (value[i] - target[i]) * tangent[i])
            .sum::<f64>();
        if gradient < 0.0 {
            lo = t;
        } else {
            hi = t;
        }
        let next = (t - gradient / squared).clamp(lo, hi);
        if (next - t).abs() <= 1e-14 * t.abs().max(1.0) {
            t = next;
            break;
        }
        t = next;
    }
    let parameter = rational(t)?;
    let actual = point_at(curve, &parameter, dec)?;
    let error = (0..3).fold(q(0), |sum, i| sum + (&actual[i] - &point[i]).abs());
    if error > *tolerance {
        return Err(bad(format!(
            "fillet rail misses its end border by {error} mm against {tolerance} mm"
        )));
    }
    if parameter <= bounds[0] || parameter >= bounds[1] {
        return Err(bad(
            "fillet rail does not end strictly inside its adjacent border",
        ));
    }
    Ok(parameter)
}
fn domain(atlas: &RationalAtlas) -> [[Rational; 2]; 2] {
    let mut result = atlas.charts()[0].patch().domain().clone();
    for chart in &atlas.charts()[1..] {
        for (axis, side) in result.iter_mut().enumerate() {
            side[0] = side[0].clone().min(chart.patch().domain()[axis][0].clone());
            side[1] = side[1].clone().max(chart.patch().domain()[axis][1].clone());
        }
    }
    result
}

/// A spline edge rounded on a laid-out body, before anything is measured.
#[derive(Clone, Debug)]
pub struct NumericalFilletBuilt {
    /// The body with the round cut into it.
    pub edit: BodyEdit,
    /// The fitted carrier of the round, with its sampled rolling-ball checks.
    pub fillet: NumericalSplineFillet,
    /// How many controls of the supports' copies were held to the physical support box
    /// or to the end borders. This does not move the rails in space.
    pub constrained_parameter_controls: usize,
}

/// Rounds the edge named `edge` of a laid-out body, which joins two retained spline faces.
///
/// `tolerance_mm`, at most 1 micrometre, is the fit target; the edge has to lie on a
/// border of its supports within `within_mm`. The face of the round is named after the
/// edge and `key`. The caller says which step it comes from and measures the body.
pub fn build(
    source: &BodyEdit,
    edge: &str,
    key: &str,
    radius: &Rational,
    tolerance_mm: &Rational,
    within_mm: &Rational,
    dec: &mut Decider,
) -> Result<NumericalFilletBuilt, Refusal> {
    guarded(|| build_impl(source, edge, key, radius, tolerance_mm, within_mm, dec))
}

fn guarded<T>(run: impl FnOnce() -> Result<T, Refusal>) -> Result<T, Refusal> {
    if catallax_numbers::operation_budget_active() {
        return run();
    }
    let (result, work) =
        catallax_numbers::with_operation_budget(catallax_topology::numerical::DEFAULT_WORK, run);
    if work.exhausted {
        Err(Refusal::new(
            "numbers.operation-budget",
            "numerical fillet exhausted its operation allowance",
        ))
    } else {
        result
    }
}

/// Where a vertex is on a face, by face and vertex.
type Parameters = BTreeMap<(usize, usize), [Rational; 2]>;

/// The tag of a rail's use on its own blend face (decision Q8, section 4.4).
///
/// The rail is a border row of the blend surface's control net, with the
/// surface's own knots and weights along it
/// (`catallax_shapes::spline_fillet::numerical_carrier`), and the surface is
/// clamped across. So the surface's parameter line at that border is the rail,
/// exactly: the bound is zero. The same holds for the two u/v endpoints of the
/// use, which lie on that line.
pub(super) fn blend_row() -> catallax_topology::numerical::CopyTag {
    catallax_topology::numerical::CopyTag::Derived {
        from: catallax_topology::numerical::CopySource::Carrier,
        rule: catallax_topology::numerical::CopyRule::BlendRow,
        bound: Rational::zero(),
    }
}

fn constrained_rail(
    curve: &BSplineCurve,
    interval: &[Rational; 2],
    endpoints: &[[Rational; 2]; 2],
    bounds: Option<&[[Rational; 2]; 2]>,
    dec: &mut Decider,
) -> Result<(BSplineCurve, usize), Refusal> {
    let forward = interval[0] < interval[1];
    let (range, ends) = if forward {
        (interval.clone(), endpoints.clone())
    } else {
        (
            [interval[1].clone(), interval[0].clone()],
            [endpoints[1].clone(), endpoints[0].clone()],
        )
    };
    let degree = curve.degree();
    let mut controls = Vec::new();
    let mut weights = Vec::new();
    let mut knots = vec![range[0].clone(); degree + 1];
    let mut changed = 0;
    for (span, old) in curve.spans() {
        let lo = old[0].clone().max(range[0].clone());
        let hi = old[1].clone().min(range[1].clone());
        if lo >= hi {
            continue;
        }
        let data = curve.span_bezier_controls_on(span, [&lo, &hi], dec)?;
        let first = controls.is_empty();
        for (index, h) in data.into_iter().enumerate() {
            if !first && index == 0 {
                continue;
            }
            let weight = scalar(&h[3], dec)?;
            let mut uv = [
                scalar(&(&h[0] / &h[3]), dec)?,
                scalar(&(&h[1] / &h[3]), dec)?,
            ];
            if let Some(bounds) = bounds {
                for axis in 0..2 {
                    let next = uv[axis]
                        .clone()
                        .max(bounds[axis][0].clone())
                        .min(bounds[axis][1].clone());
                    changed += usize::from(next != uv[axis]);
                    uv[axis] = next;
                }
            }
            controls.push(Point3::new(
                uv[0].clone().into(),
                uv[1].clone().into(),
                Real::zero(),
            ));
            weights.push(Real::from_rational(weight));
        }
        if hi < range[1] {
            knots.extend(std::iter::repeat_n(hi, degree));
        }
    }
    if controls.len() < degree + 1 {
        return Err(bad("a finite support pcurve has no clipped span"));
    }
    let last = controls.len() - 1;
    let original = [
        [scalar(&controls[0].x, dec)?, scalar(&controls[0].y, dec)?],
        [
            scalar(&controls[last].x, dec)?,
            scalar(&controls[last].y, dec)?,
        ],
    ];
    if original != ends {
        // One affine UV map preserves the curve's knot spans and weights.
        // Moving only its end pole can reverse a tiny clipped first/last span.
        let direction: [Rational; 2] =
            std::array::from_fn(|axis| &original[1][axis] - &original[0][axis]);
        let norm = &direction[0] * &direction[0] + &direction[1] * &direction[1];
        let shifts: [[Rational; 2]; 2] = std::array::from_fn(|end| {
            std::array::from_fn(|axis| &ends[end][axis] - &original[end][axis])
        });
        if norm.sign() == Sign::Zero {
            if shifts[0] != shifts[1] {
                return Err(bad(
                    "coincident pcurve ends require different canonical positions",
                ));
            }
        } else {
            let orientation = (0..2).fold(Rational::zero(), |sum, axis| {
                sum + &direction[axis] * &(&ends[1][axis] - &ends[0][axis])
            });
            if orientation.sign() != Sign::Positive {
                return Err(bad(
                    "canonical pcurve contacts reverse the retained UV chord",
                ));
            }
        }
        let change: [Rational; 2] = std::array::from_fn(|axis| &shifts[1][axis] - &shifts[0][axis]);
        for point in &mut controls {
            dec.charge_work(1)?;
            let old = [scalar(&point.x, dec)?, scalar(&point.y, dec)?];
            let share = if norm.sign() == Sign::Zero {
                Rational::zero()
            } else {
                let along = (0..2).fold(Rational::zero(), |sum, axis| {
                    sum + &(&old[axis] - &original[0][axis]) * &direction[axis]
                });
                &along / &norm
            };
            let uv: [Rational; 2] = std::array::from_fn(|axis| {
                &old[axis] + &shifts[0][axis] + (&share * &change[axis])
            });
            changed += usize::from(uv != old);
            *point = Point3::new(uv[0].clone().into(), uv[1].clone().into(), Real::zero());
        }
    }
    knots.extend(std::iter::repeat_n(range[1].clone(), degree + 1));
    Ok((
        BSplineCurve::new(degree, knots, controls, weights, dec)?,
        changed,
    ))
}
fn parameter_line(
    range: [&Rational; 2],
    side: usize,
    dec: &mut Decider,
) -> Result<BSplineCurve, Refusal> {
    BSplineCurve::new(
        1,
        vec![
            range[0].clone(),
            range[0].clone(),
            range[1].clone(),
            range[1].clone(),
        ],
        range
            .map(|tau| Point3::new(tau.clone().into(), q(side as i64).into(), Real::zero()))
            .to_vec(),
        vec![Real::one(); 2],
        dec,
    )
}
fn at_stage(stage: &str, mut refusal: Refusal) -> Refusal {
    refusal.detail = format!("numerical spline fillet {stage}: {}", refusal.detail);
    refusal
}

fn build_impl(
    source: &BodyEdit,
    edge_key: &str,
    key: &str,
    radius: &Rational,
    tolerance_mm: &Rational,
    within_mm: &Rational,
    dec: &mut Decider,
) -> Result<NumericalFilletBuilt, Refusal> {
    if key.is_empty()
        || radius.sign() != Sign::Positive
        || tolerance_mm.sign() != Sign::Positive
        || *tolerance_mm > Rational::parse("0.001").unwrap()
    {
        return Err(bad(
            "a numerical fillet needs an operation key, positive radius and stated tolerance at most 1 micrometre",
        ));
    }
    let mut cut = Cut::of(source, dec)?;
    let original = cut.clone();
    let selected = original
        .edge(edge_key)
        .ok_or_else(|| bad("selected numerical edge does not exist"))?;
    let input = original.edit.edge_ends(selected);
    let uses: Vec<[usize; 3]> = original
        .uses
        .iter()
        .enumerate()
        .flat_map(|(face, rows)| {
            rows.iter().enumerate().flat_map(move |(row, uses)| {
                let uses = uses.iter().enumerate();
                let own = uses.filter(move |(_, own)| own.used.edge == selected);
                own.map(move |(at, _)| [face, row, at])
            })
        })
        .collect();
    let [[first, row_a, at_a], [second, row_b, at_b]] = <[_; 2]>::try_from(uses)
        .map_err(|_| bad("selected numerical edge does not have exactly two uses"))?;
    if row_a != 0 || row_b != 0 {
        return Err(bad(
            "this numerical spline fillet requires an edge on both outer boundaries",
        ));
    }
    let sides = [first, second];
    let trims = [
        original.uses[first][0][at_a].clone(),
        original.uses[second][0][at_b].clone(),
    ];
    if trims[0].used.sense == trims[1].used.sense {
        return Err(bad("selected edge uses do not oppose each other"));
    }
    let uv = trims.each_ref().map(coedge_uv);
    let axes = [along(&uv[0])?, along(&uv[1])?];
    let physical = [
        atlas(source.surface(first), dec)?,
        atlas(source.surface(second), dec)?,
    ];
    let turns = [0, 1].map(|i| {
        let sense = source.sense(sides[i]);
        directions(&physical[i], &trims[i], sense, within_mm, dec)
    });
    let [turn_a, turn_b] = turns;
    let turns = [turn_a?, turn_b?];
    let convex =
        |a: usize, b: usize| (0..3).map(|i| turns[a][0][i] * turns[b][1][i]).sum::<f64>() < 0.0;
    if !convex(0, 1) || !convex(1, 0) {
        return Err(bad(
            "this numerical spline fillet requires a convex selected edge",
        ));
    }
    let extended = [
        NumericalFilletSpine::extended_support(
            &physical[0],
            axes[0],
            &Rational::from_ratio(1, 4).unwrap(),
            dec,
        )
        .map_err(|error| at_stage("first support extension", error))?,
        NumericalFilletSpine::extended_support(
            &physical[1],
            axes[1],
            &Rational::from_ratio(1, 4).unwrap(),
            dec,
        )
        .map_err(|error| at_stage("second support extension", error))?,
    ];
    let mut range = [uv[0][0][axes[0]].clone(), uv[0][1][axes[0]].clone()];
    range.sort();
    let margin = (&range[1] - &range[0]).mul_pow2(-3);
    range = [&range[0] - &margin, &range[1] + &margin];
    let share = (&range[0] - &uv[0][0][axes[0]]) / (&uv[0][1][axes[0]] - &uv[0][0][axes[0]]);
    let second_seed: [Rational; 2] =
        std::array::from_fn(|i| &uv[1][0][i] + &(&(&uv[1][1][i] - &uv[1][0][i]) * &share));
    let first_seed =
        &uv[0][0][1 - axes[0]] + &(&(&uv[0][1][1 - axes[0]] - &uv[0][0][1 - axes[0]]) * &share);
    let seed = [first_seed, second_seed[0].clone(), second_seed[1].clone()];
    let distances = signed_offsets(sides.map(|face| source.sense(face)), radius);
    let [first, second] = extended;
    let [first_distance, second_distance] = distances;
    let supports = [
        catallax_shapes::NumericalFilletSupport::new(
            Surface::BSpline(first.into()),
            first_distance,
            dec,
        )?,
        catallax_shapes::NumericalFilletSupport::new(
            Surface::BSpline(second.into()),
            second_distance,
            dec,
        )?,
    ];
    let spine =
        NumericalFilletSpine::trace(supports, axes[0], range, seed, tolerance_mm.clone(), dec)
            .map_err(|error| at_stage("centre reconstruction", error))?;
    let fillet = NumericalSplineFillet::fit(spine, dec)
        .map_err(|error| at_stage("carrier reconstruction", error))?;
    let caps = [
        end_face(&original, input[0], sides)?,
        end_face(&original, input[1], sides)?,
    ];
    if caps[0] == caps[1] {
        return Err(bad(
            "a numerical spline fillet needs two distinct end faces",
        ));
    }
    let planes = [
        plane(source.surface(caps[0]), dec)?,
        plane(source.surface(caps[1]), dec)?,
    ];
    let cuts = [
        fillet
            .plane_cut(planes[0].0.clone(), planes[0].1.clone(), dec)
            .map_err(|error| at_stage("first end-plane cut", error))?,
        fillet
            .plane_cut(planes[1].0.clone(), planes[1].1.clone(), dec)
            .map_err(|error| at_stage("second end-plane cut", error))?,
    ];
    let mut parameters: Parameters = BTreeMap::new();
    let mut rail_vertices = [[0usize; 2]; 2];
    for side in 0..2 {
        for end in 0..2 {
            let tau = &cuts[end].tau_ends()[side];
            let curve = fillet
                .rail(side)
                .ok_or_else(|| bad("fitted numerical rail is missing"))?;
            let point = curve.evaluate_box([tau, tau], 128, dec)?.map(|v| v.mid());
            let [support, cap] = [sides[side], caps[end]].map(|face| source.face_key(face));
            let name = format!("{key}/rail/{support}/end/{cap}");
            rail_vertices[side][end] = cut.edit.add_vertex(&name, point);
        }
    }
    let mut rail_uv: [[[Rational; 2]; 2]; 2] =
        std::array::from_fn(|_| std::array::from_fn(|_| std::array::from_fn(|_| q(0))));
    for side in 0..2 {
        for end in 0..2 {
            let border = neighbour(&original, sides[side], selected, input[end])?;
            let vertex = rail_vertices[side][end];
            let at = cut.edit.position(vertex)?;
            let t = project(source, border, &at, within_mm.min(tolerance_mm), dec)?;
            let slot = usize::from(source.edge_ends(border)[1] == input[end]);
            let mut side_uv = None;
            let moved = |face: usize, uv: &[Rational; 2]| {
                if face == sides[side] {
                    side_uv = Some(uv.clone());
                }
            };
            cut.end_at([border, slot], vertex, &t, moved, dec)?;
            let uv = side_uv.ok_or_else(|| bad("edited border has no support occurrence"))?;
            rail_uv[side][end] = uv.clone();
            parameters.insert((sides[side], vertex), uv);
        }
    }
    let mut rails = [0; 2];
    let mut constrained_parameter_controls = 0;
    for (side, use_index) in [at_a, at_b].into_iter().enumerate() {
        let interval = [
            cuts[0].tau_ends()[side].clone(),
            cuts[1].tau_ends()[side].clone(),
        ];
        let (curve, changed) = constrained_rail(
            fillet
                .parameter_rail(side)
                .ok_or_else(|| bad("support pcurve is missing"))?,
            &interval,
            &rail_uv[side],
            Some(&domain(&physical[side])),
            dec,
        )?;
        constrained_parameter_controls += changed;
        rails[side] = cut.edit.add_edge(
            &format!("{key}/rail/{}", source.face_key(sides[side])),
            Curve::BSpline(fillet.rail(side).unwrap().clone()),
            rail_vertices[side],
            interval,
        )?;
        let sense = trims[side].used.sense;
        let ends = walked(&cut.edit, rails[side], sense)
            .map(|vertex| parameters[&(sides[side], vertex)].clone());
        cut.uses[sides[side]][0][use_index] = Placed::new(rails[side], sense, ends, Some(curve));
    }
    let mut cut_edges = [0; 2];
    for end in 0..2 {
        cut_edges[end] = cut.edit.add_edge(
            &format!("{key}/cap/{}", source.face_key(caps[end])),
            Curve::BSpline(cuts[end].curve().clone()),
            [rail_vertices[0][end], rail_vertices[1][end]],
            [q(0), q(1)],
        )?;
    }
    let closings = [0, 1].map(|end| Closing {
        face: caps[end],
        edge: cut_edges[end],
        copy: None,
    });
    cut.close(closings.into(), &parameters, dec)?;
    let boundary = blend_boundary(
        &fillet,
        rails,
        trims.each_ref().map(|own| own.used.sense),
        &[0, 1].map(|side| [0, 1].map(|end| cuts[end].tau_ends()[side].clone())),
        [0, 1].map(|end| (cut_edges[end], cuts[end].parameters().clone())),
        dec,
    )?;
    let carrier = fillet.surface().source();
    let native = carrier.domain();
    let tau = (native[0][0] + native[0][1]).mul_pow2(-1);
    let half = Rational::from_ratio(1, 2).unwrap();
    let jet = carrier.jet_box([&tau, &tau], [&half, &half], 64, dec)?;
    let du = jet.first[0].each_ref().map(|v| v.mid().to_f64_nearest());
    let dv = jet.first[1].each_ref().map(|v| v.mid().to_f64_nearest());
    let normal = [
        du[1] * dv[2] - du[2] * dv[1],
        du[2] * dv[0] - du[0] * dv[2],
        du[0] * dv[1] - du[1] * dv[0],
    ];
    let centre = fillet
        .spine()
        .centre_curve()
        .evaluate_box([&tau, &tau], 128, dec)?;
    let direction = (0..3)
        .map(|i| {
            normal[i] * (jet.value[i].mid().to_f64_nearest() - centre[i].mid().to_f64_nearest())
        })
        .sum::<f64>();
    if !direction.is_finite() || direction == 0.0 {
        return Err(bad("numerical fillet material orientation is unresolved"));
    }
    cut.add_face(
        &format!("{key}/blend/{edge_key}"),
        Surface::BSpline(SplineSupport::RationalAtlas(fillet.surface().clone())),
        if direction > 0.0 {
            Sense::Same
        } else {
            Sense::Reversed
        },
        boundary,
    )?;
    Ok(NumericalFilletBuilt {
        edit: cut.finish()?,
        fillet,
        constrained_parameter_controls,
    })
}

/// The boundary of a round between two rails: along the first against the support's use
/// of it, across one end, back along the second and across the other end. `taus` are the
/// round's parameters at the ends of each rail, and `ends` the edge at each end with its
/// copy on the round. The rails are rows of its surface.
fn blend_boundary(
    fillet: &NumericalSplineFillet,
    rails: [usize; 2],
    senses: [Sense; 2],
    taus: &[[Rational; 2]; 2],
    ends: [(usize, BSplineCurve); 2],
    dec: &mut Decider,
) -> Result<Vec<Placed>, Refusal> {
    let placed = |edge, sense, [from, to]: UseEnds, copy| {
        let ends = if sense == Sense::Same {
            [from, to]
        } else {
            [to, from]
        };
        Placed::new(edge, sense, ends, Some(copy))
    };
    let mut rows = Vec::with_capacity(2);
    for side in 0..2 {
        let rail = fillet
            .rail(side)
            .ok_or_else(|| bad("a rolling rail is missing"))?;
        let places = taus[side].clone().map(|tau| [tau, q(side as i64)]);
        let copy = parameter_line(rail.domain(), side, dec)?;
        let mut row = placed(rails[side], flip(senses[side]), places, copy);
        row.used.tag = blend_row();
        rows.push(row);
    }
    let forward = rows[0].used.sense == Sense::Same;
    let across = |end: usize| [0, 1].map(|side| [taus[side][end].clone(), q(side as i64)]);
    let [low, high] = ends;
    let (reached, left) = if forward {
        ((high, across(1)), (low, across(0)))
    } else {
        ((low, across(0)), (high, across(1)))
    };
    let ((edge, copy), places) = reached;
    rows.insert(1, placed(edge, Sense::Same, places, copy));
    let ((edge, copy), places) = left;
    rows.push(placed(edge, Sense::Reversed, places, copy));
    Ok(rows)
}

fn signed_offsets(senses: [Sense; 2], radius: &Rational) -> [Rational; 2] {
    senses.map(|sense| {
        if sense == Sense::Same {
            -radius
        } else {
            radius.clone()
        }
    })
}

/// Shared by the property tests of the producers that tag a copy as derived.
#[cfg(test)]
pub(super) mod tag_audit {
    use super::*;
    use catallax_topology::numerical::{CopyRule, FittedBody, NumericalOptions, audit_traces};
    use catallax_topology::{BodyKind, Shells};

    /// SplitMix64 (Steele, Lea and Flood, OOPSLA 2014).
    pub struct Stream(u64);

    impl Stream {
        /// A stream from `CATALLAX_TAG_SEED`, or from the clock. The seed is
        /// printed so that a failing run can be repeated.
        pub fn seeded(test: &str) -> Self {
            let seed = std::env::var("CATALLAX_TAG_SEED")
                .ok()
                .and_then(|text| text.parse().ok())
                .unwrap_or_else(|| {
                    std::time::SystemTime::now()
                        .duration_since(std::time::UNIX_EPOCH)
                        .map_or(0, |since| since.as_nanos() as u64)
                });
            println!("{test}: CATALLAX_TAG_SEED={seed}");
            Self(seed)
        }
        fn next(&mut self) -> u64 {
            self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
            let mut z = self.0;
            z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
            z ^ (z >> 31)
        }
        /// A whole number in `lo..=hi`.
        pub fn between(&mut self, lo: i64, hi: i64) -> i64 {
            lo + (self.next() % (hi - lo + 1) as u64) as i64
        }
    }

    /// A rounded body measured within `tolerance`. `shells` are those of the body before.
    pub fn measured(
        edit: BodyEdit,
        shells: Shells,
        tolerance: &Rational,
        dec: &mut Decider,
    ) -> FittedBody {
        let shells = edit.shells_with_new(shells).unwrap();
        let options = NumericalOptions {
            tolerance_mm: tolerance.clone(),
            vertex_tolerance_mm: None,
        };
        FittedBody::measured(edit, BodyKind::Solid, &shells, options, dec).unwrap()
    }

    /// The area inside the boundaries of the flat face whose plane is at `coordinate` along
    /// an axis, from the edges' own curves.
    pub fn flat_area(body: &FittedBody, axis: usize, coordinate: f64) -> f64 {
        let (edit, dec) = (body.edit().unwrap(), Decider::default());
        let number = |x: &Real| x.as_rational().unwrap_or_else(|| q(0)).to_f64_nearest();
        let face = (0..edit.faces().len())
            .find(|face| {
                let Surface::Plane(plane) = edit.surface(*face) else {
                    return false;
                };
                let origin = [&plane.origin.x, &plane.origin.y, &plane.origin.z].map(number);
                let normal = [&plane.normal.x, &plane.normal.y, &plane.normal.z].map(number);
                normal[axis] != 0.0 && (origin[axis] - coordinate).abs() < 1e-12
            })
            .unwrap();
        let [x, y] = [(axis + 1) % 3, (axis + 2) % 3];
        let mut twice = 0.0;
        for own in edit.uses(face).unwrap().iter().flatten() {
            let way = if own.sense == Sense::Same { 1.0 } else { -1.0 };
            let [from, to] = edit
                .edge_ends(own.edge)
                .map(|end| edit.position(end).unwrap());
            let Curve::BSpline(curve) = edit.curve(own.edge) else {
                let [a, b] = [from, to].map(|p| p.map(|x| x.to_f64_nearest()));
                twice += way * (a[x] * b[y] - a[y] * b[x]);
                continue;
            };
            let [start, end] = edit.parameters(own.edge).map(Rational::to_f64_nearest);
            let way = if start < end { way } else { -way };
            let (low, high) = (start.min(end), start.max(end));
            for (_, span) in curve.spans() {
                let lo = span[0].to_f64_nearest().max(low);
                let hi = span[1].to_f64_nearest().min(high);
                if lo >= hi {
                    continue;
                }
                let (middle, half) = (0.5 * (lo + hi), 0.5 * (hi - lo));
                // Gauss's rule at five places.
                for (node, weight) in [
                    (0.0, 0.568_888_888_888_888_9),
                    (0.538_469_310_105_683_1, 0.478_628_670_499_366_5),
                    (-0.538_469_310_105_683_1, 0.478_628_670_499_366_5),
                    (0.906_179_845_938_664, 0.236_926_885_056_189_1),
                    (-0.906_179_845_938_664, 0.236_926_885_056_189_1),
                ] {
                    let t = Rational::from_f64_exact(middle + half * node).unwrap();
                    let jet = curve.jet_box([&t, &t], 64, &dec).unwrap();
                    let p = jet.value.map(|v| v.mid().to_f64_nearest());
                    let d = jet.first.map(|v| v.mid().to_f64_nearest());
                    twice += way * half * weight * (p[x] * d[y] - p[y] * d[x]);
                }
            }
        }
        0.5 * twice.abs()
    }

    /// The audit of decision Q8 on one fillet body. Every blend face has two
    /// rail uses tagged as rows of its surface with a zero bound, which
    /// are not measured. The full check on each
    /// must find the gap inside the bound plus its measurement error.
    pub fn assert_blend_rows(body: &FittedBody, blend_faces: usize) {
        let rows = audit_traces(&body.model, body.body, &mut Decider::default()).unwrap();
        assert_eq!(rows.len(), 2 * blend_faces);
        let tagged: BTreeSet<_> = rows.iter().map(|row| row.face).collect();
        assert_eq!(tagged.len(), blend_faces, "{tagged:?}");
        for row in &rows {
            let key = body.model.face_key(row.face).unwrap();
            assert!(key.contains("/blend/"), "{row:?}");
            assert_eq!(row.rule, CopyRule::BlendRow, "{row:?}");
            assert!(row.bound_mm.is_zero(), "{row:?}");
            assert!(row.holds(), "a blend rail is off its row: {row:?}");
        }
    }
}
