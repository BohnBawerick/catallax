//! The parameter wires of a face on a cylinder or a cone.
//!
//! A circle square to the axis and a generator are straight in the surface's
//! own parameters, the angle about the axis and the height or slant along it.
//! A face bounded by those is unrolled into them, with any number of loops. Two
//! loops that each go once round the axis are one wire, joined along a generator
//! that runs from a corner of one to a corner of the other and crosses no edge.
//! The branch of each angle comes from the directed arcs, never from a fit.

use std::collections::BTreeMap;

use catallax_numbers::{Ball, Outcome, Rational, Real, Sign};
use catallax_shapes::{Circle, Curve, Point3, RVector3, Surface};
use catallax_topology::{EdgeId, Face, Loop, Sense, VertexId};

use super::{Exporter, IgesError, Value, ex, text};

/// Where a rim meets the seam.
#[derive(Clone)]
enum Reach {
    /// At the corner that the run at this place starts from.
    Corner(End, usize),
    /// Inside the arc at this place, cut in these two parts.
    Cut(usize, [Run; 2]),
}

impl Reach {
    fn end(&self) -> End {
        match self {
            Self::Corner(end, _) => *end,
            Self::Cut(_, halves) => halves[1].ends[0],
        }
    }
}

/// The surface's own frame.
struct Axial {
    origin: [Rational; 3],
    axis: [Rational; 3],
    reference: [Rational; 3],
    transverse: [Rational; 3],
    /// The radius of a cylinder, or the slope of a cone.
    size: Rational,
    cone: bool,
}

/// A point of the boundary in the surface's parameters.
#[derive(Clone)]
struct Corner {
    u: Rational,
    /// The height of a cylinder's point, or a cone point's slant distance.
    v: Rational,
    /// The height along the axis.
    height: Rational,
    radius: Rational,
    /// The way from the axis to the point.
    radial: [Rational; 3],
}

#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum End {
    Vertex(VertexId),
    /// The one vertex a ring edge is written with.
    Ring(EdgeId),
    /// Where an arc is cut in two.
    Cut(EdgeId),
}

#[derive(Clone, Copy)]
enum Of {
    Edge(EdgeId),
    /// A row of the edge list: a seam, or half of a cut arc.
    Row(usize),
}

/// An edge of a loop, in the direction the loop runs.
#[derive(Clone)]
struct Run {
    of: Of,
    /// Whether the loop runs as the written curve does.
    orientation: bool,
    ends: [End; 2],
    /// The angle it turns through, in degrees; none along a generator.
    turn: Rational,
}

fn whole() -> Rational {
    Rational::from_i64(360)
}

/// An angle brought into 0 to 360.
fn wrapped(angle: &Rational) -> Rational {
    let turns = (angle / &whole()).floor();
    angle - &(&whole() * &Rational::from_integer(turns))
}

impl Exporter<'_> {
    /// The wires of `face` unrolled, or nothing for a face with no such wires:
    /// one with another curve or a point as a loop, or whose two rims have no
    /// corners on one clear generator. Its loops are then written as they are.
    pub(super) fn unroll(&mut self, face: &Face) -> Result<Option<Vec<usize>>, IgesError> {
        let frame = self.axial(face)?;
        if !self.settles(ex::dot(&frame.axis, &frame.reference)) {
            return Ok(None);
        }
        let mut loops = Vec::new();
        let mut corners = BTreeMap::new();
        // Rings that are not written yet, whose vertex can go where a seam needs it.
        let mut free = Vec::new();
        for lp in &face.loops {
            let Loop::Coedges(mut coedges) = self.model.loop_(*lp).clone() else {
                return Ok(None);
            };
            if face.sense == Sense::Reversed {
                coedges.reverse();
            }
            let mut runs = Vec::new();
            for coedge in coedges {
                let coedge = self.model.coedge(coedge).clone();
                let edge = self.model.edge(coedge.edge).clone();
                let curve = self.model.geom().curve(edge.curve).clone();
                let same = match curve {
                    Curve::Line(_) => true,
                    Curve::Circle(_) => edge.sense == Sense::Same,
                    _ => return Ok(None),
                };
                let orientation =
                    ((coedge.sense == Sense::Same) == same) == (face.sense == Sense::Same);
                let forward = (coedge.sense == Sense::Same) == (face.sense == Sense::Same);
                let ends = match (edge.start, edge.end) {
                    (Some(start), Some(end)) => {
                        let (a, b) = if forward { (start, end) } else { (end, start) };
                        for v in [a, b] {
                            if corners.contains_key(&End::Vertex(v)) {
                                continue;
                            }
                            self.vertex(v)?;
                            let p = self.points[self.vertices[&v] - 1].clone();
                            let Some(corner) = self.corner(&frame, &p)? else {
                                return Ok(None);
                            };
                            corners.insert(End::Vertex(v), corner);
                        }
                        [End::Vertex(a), End::Vertex(b)]
                    }
                    (None, None) => {
                        if !matches!(curve, Curve::Circle(_)) {
                            return Ok(None);
                        }
                        let start = match self.edges.get(&coedge.edge) {
                            Some(&(index, _)) => {
                                let point = self.row_vertex(index, 2);
                                self.points[point - 1].clone()
                            }
                            None => {
                                free.push(coedge.edge);
                                let start = match self.starts.get(&coedge.edge) {
                                    Some(point) => point.clone(),
                                    None => curve.parameter_origin(self.model.geom()),
                                };
                                self.position(&start)?
                            }
                        };
                        let Some(corner) = self.corner(&frame, &start)? else {
                            return Ok(None);
                        };
                        corners.insert(End::Ring(coedge.edge), corner);
                        [End::Ring(coedge.edge); 2]
                    }
                    _ => return Ok(None),
                };
                let [a, b] = ends.map(|end| corners[&end].clone());
                // The way along the circle for a turn in degrees, or a little more.
                let along = |turn: &Rational| &(&a.radius * turn) / &Rational::from_i64(50);
                let turn = match curve {
                    Curve::Circle(circle) => {
                        let center = self.position(&circle.center)?;
                        let normal = self.unit(&circle.normal)?;
                        let expected = std::array::from_fn(|i| {
                            &frame.origin[i] + &(&a.height * &frame.axis[i])
                        });
                        if !self.settles(&a.height - &b.height)
                            || !self.settles(ex::bound(&ex::sub(&center, &expected)))
                            || !self.settles(ex::bound(&ex::cross(&normal, &frame.axis)))
                        {
                            return Ok(None);
                        }
                        let increasing =
                            (ex::dot(&normal, &frame.axis) > Rational::zero()) == orientation;
                        if ends[0] == ends[1] {
                            if increasing { whole() } else { -whole() }
                        } else {
                            let mut turn = &b.u - &a.u;
                            if increasing && turn < Rational::zero() {
                                turn = &turn + &whole();
                            } else if !increasing && turn > Rational::zero() {
                                turn = &turn - &whole();
                            }
                            if along(&turn.abs()) <= self.slack() {
                                return Ok(None);
                            }
                            turn
                        }
                    }
                    _ => {
                        if !self.settles(along(&(&a.u - &b.u)))
                            || (&a.height - &b.height).abs() <= self.slack()
                        {
                            return Ok(None);
                        }
                        Rational::zero()
                    }
                };
                runs.push(Run {
                    of: Of::Edge(coedge.edge),
                    orientation,
                    ends,
                    turn,
                });
            }
            // A loop must close, and its arcs add up to whole turns.
            if runs.is_empty()
                || (0..runs.len()).any(|i| runs[i].ends[1] != runs[(i + 1) % runs.len()].ends[0])
            {
                return Ok(None);
            }
            loops.push(runs);
        }
        let turns = |runs: &[Run]| {
            runs.iter()
                .fold(Rational::zero(), |sum, run| &sum + &run.turn)
        };
        let (round, mut flat): (Vec<_>, Vec<_>) =
            loops.into_iter().partition(|runs| !turns(runs).is_zero());
        let mut wires = Vec::new();
        // The angle from which the holes of the wire lie within one turn.
        let low;
        match <[Vec<Run>; 2]>::try_from(round) {
            Ok([first, second]) => {
                let turn = turns(&first);
                if turn.abs() != whole() || turns(&second) != -turn.clone() {
                    return Ok(None);
                }
                let Some([mut first, mut second]) =
                    self.seam(&frame, [first, second], &flat, &mut corners, &free)?
                else {
                    return Ok(None);
                };
                let ends = [first[0].ends[0], second[0].ends[0]];
                // The wire runs down from a whole turn when the first rim
                // would otherwise go below zero from its start.
                let u = corners[&ends[0]].u.clone();
                let u = if turn.sign() == Sign::Negative && u.is_zero() {
                    whole()
                } else {
                    u
                };
                low = u.clone().min(&u + &turn);
                let seam = self.seam_edge(ends)?;
                let across = |ends| Run {
                    of: Of::Row(seam),
                    orientation: true,
                    ends,
                    turn: Rational::zero(),
                };
                first.push(across(ends));
                second.push(Run {
                    orientation: false,
                    ..across([ends[1], ends[0]])
                });
                first.append(&mut second);
                wires.push((first, u));
            }
            Err(round) if round.is_empty() && !flat.is_empty() => {
                // The loop that reaches farthest round holds the others.
                let reach = |runs: &[Run]| {
                    let mut at = Rational::zero();
                    let (mut least, mut most) = (Rational::zero(), Rational::zero());
                    for run in runs {
                        at = &at + &run.turn;
                        least = least.min(at.clone());
                        most = most.max(at.clone());
                    }
                    [least, most]
                };
                let outer = (0..flat.len())
                    .max_by(|&i, &j| {
                        let width = |k: usize| {
                            let [least, most] = reach(&flat[k]);
                            &most - &least
                        };
                        width(i).cmp(&width(j))
                    })
                    .expect("a loop");
                let outer = flat.remove(outer);
                let u = corners[&outer[0].ends[0]].u.clone();
                low = &u + &reach(&outer)[0];
                wires.push((outer, u));
            }
            Err(_) => return Ok(None),
        }
        for hole in flat {
            let mut at = Rational::zero();
            let mut least = Rational::zero();
            for run in &hole {
                at = &at + &run.turn;
                least = least.min(at.clone());
            }
            let start = &corners[&hole[0].ends[0]].u;
            let u = &(&low + &wrapped(&(&(start + &least) - &low))) - &least;
            wires.push((hole, u));
        }
        let mut written = Vec::with_capacity(wires.len());
        for (runs, u) in wires {
            written.push(self.wire(&corners, runs, u)?);
        }
        Ok(Some(written))
    }

    fn axial(&mut self, face: &Face) -> Result<Axial, IgesError> {
        let (origin, axis, reference, size, cone) =
            match self.model.geom().surface(face.surface).clone() {
                Surface::Cylinder(c) => (
                    self.origin(&c.origin)?,
                    self.unit(&c.axis)?,
                    self.unit(&c.ref_dir)?,
                    self.number(&c.radius())?,
                    false,
                ),
                Surface::Cone(c) => (
                    self.origin(&c.apex)?,
                    self.unit(&c.axis)?,
                    self.unit(&c.ref_dir)?,
                    ex::rational(&c.slope, self.dec)?,
                    true,
                ),
                _ => unreachable!("caller selects a cylinder or a cone"),
            };
        let transverse = ex::cross(&axis, &reference);
        Ok(Axial {
            origin,
            axis,
            reference,
            transverse,
            size,
            cone,
        })
    }

    /// A written point in the surface's parameters; nothing for one off the
    /// surface, or at a cone's apex or beyond it.
    fn corner(&mut self, frame: &Axial, p: &[Rational; 3]) -> Result<Option<Corner>, IgesError> {
        let d = ex::sub(p, &frame.origin);
        let height = ex::dot(&d, &frame.axis);
        let radial = std::array::from_fn(|i| &d[i] - &(&height * &frame.axis[i]));
        let radius = if frame.cone {
            &height * &frame.size
        } else {
            frame.size.clone()
        };
        if radius <= Rational::zero() || (frame.cone && height <= Rational::zero()) {
            return Ok(None);
        }
        // A point off the radius by `e` has `d.d - r r` near `2 r e`.
        let off = &(&ex::dot(&radial, &radial) - &(&radius * &radius)) / &radius;
        if !self.settles(off) {
            return Ok(None);
        }
        let x = ex::dot(&radial, &frame.reference);
        let y = ex::dot(&radial, &frame.transverse);
        let (mut u, mut angle_error) = ex::degrees(&x, &y, self.dec)?;
        // Rounding can leave a vertex just short of the whole turn and the next
        // one along its generator at zero.
        let short = &whole() - &u;
        if self.settles(&(&radius * &short) / &Rational::from_i64(50)) {
            angle_error = &angle_error + &short;
            u = Rational::zero();
        }
        // A degree is less than a fiftieth of a radian.
        self.trim_error = self
            .trim_error
            .clone()
            .max(&(&radius * &angle_error) / &Rational::from_i64(50));
        let v = if frame.cone {
            let root = Real::from(ex::dot(&d, &d)).sqrt();
            let ball = self.dec.enclose_at(&root, 160)?;
            let (lower, _) = ball.mid().to_decimal_bounds(25);
            let q = Rational::parse(&lower).expect("decimal from the number library");
            let mut error = (&q - &ball.lo()).abs().max((&q - &ball.hi()).abs());
            match self.dec.compare(&root, &Real::from(q.clone())) {
                Outcome::ProvenCoincident(_) => error = Rational::zero(),
                Outcome::Refused(refusal) => return Err(refusal.into()),
                _ => {}
            }
            self.trim_error = self.trim_error.clone().max(error);
            q
        } else {
            self.shortened(height.clone())?
        };
        Ok(Some(Corner {
            u,
            v,
            height,
            radius,
            radial,
        }))
    }

    /// The two rims, each turned to start on one clear generator. A rim
    /// reaches it at a corner of its own; a ring that is not written yet takes
    /// its vertex there; an arc that is not written yet is cut there.
    fn seam(
        &mut self,
        frame: &Axial,
        rims: [Vec<Run>; 2],
        holes: &[Vec<Run>],
        corners: &mut BTreeMap<End, Corner>,
        free: &[EdgeId],
    ) -> Result<Option<[Vec<Run>; 2]>, IgesError> {
        let angles = self.angles(frame, corners)?;
        // Corners that are there already, before any arc is cut.
        for cuts in [false, true] {
            for (u, way) in &angles {
                let first = self.reach(frame, &rims[0], u, way, corners, free, cuts)?;
                if first.is_empty() {
                    continue;
                }
                let second = self.reach(frame, &rims[1], u, way, corners, free, cuts)?;
                for (a, b) in first
                    .iter()
                    .flat_map(|a| second.iter().map(move |b| (a, b)))
                {
                    let [from, to] = [a, b].map(|reach| corners[&reach.end()].clone());
                    let all = rims.iter().chain(holes).flatten();
                    if self.blocked(&from, &to, all, corners) {
                        continue;
                    }
                    self.settles(self.apart(&from, &to));
                    let (a, b) = (a.clone(), b.clone());
                    let [one, other] = rims;
                    return Ok(Some([self.turned(one, a)?, self.turned(other, b)?]));
                }
            }
        }
        Ok(None)
    }

    /// The angles a seam may stand at, each with a way from the axis: those of
    /// the corners, and between each two neighbouring ones. A clear generator,
    /// where there is one, stands at one of them.
    fn angles(
        &mut self,
        frame: &Axial,
        corners: &BTreeMap<End, Corner>,
    ) -> Result<Vec<(Rational, [Rational; 3])>, IgesError> {
        let mut at: Vec<&Corner> = corners.values().collect();
        at.sort_by(|a, b| a.u.cmp(&b.u));
        at.dedup_by(|a, b| a.u == b.u);
        let mut angles: Vec<_> = at.iter().map(|c| (c.u.clone(), c.radial.clone())).collect();
        for (k, a) in at.iter().enumerate() {
            let b = at[(k + 1) % at.len()];
            let gap = wrapped(&(&b.u - &a.u));
            // The sum of two ways points midway, or opposite where the gap is
            // more than half a turn.
            let mut way: [Rational; 3] = std::array::from_fn(|i| &a.radial[i] + &b.radial[i]);
            if gap.is_zero() || gap > Rational::from_i64(180) {
                way = way.map(|x| -x);
            }
            if ex::dot(&way, &way).is_zero() {
                way = ex::cross(&frame.axis, &a.radial);
            }
            let x = ex::dot(&way, &frame.reference);
            let y = ex::dot(&way, &frame.transverse);
            let (u, _) = ex::degrees(&x, &y, self.dec)?;
            angles.push((u, way));
        }
        Ok(angles)
    }

    /// The ways a rim can stand at the angle `u`.
    #[allow(clippy::too_many_arguments)]
    fn reach(
        &mut self,
        frame: &Axial,
        rim: &[Run],
        u: &Rational,
        way: &[Rational; 3],
        corners: &mut BTreeMap<End, Corner>,
        free: &[EdgeId],
        cuts: bool,
    ) -> Result<Vec<Reach>, IgesError> {
        let near = |exporter: &Self, corner: &Corner| {
            let turn = wrapped(&(&corner.u - u));
            let turn = turn.clone().min(&whole() - &turn);
            &(&corner.radius * &turn) / &Rational::from_i64(50) <= exporter.slack()
        };
        if let [run] = rim
            && let End::Ring(ring) = run.ends[0]
            && free.contains(&ring)
        {
            let there =
                near(self, &corners[&run.ends[0]]) || self.move_ring(frame, ring, way, corners)?;
            return Ok(there
                .then(|| Reach::Corner(run.ends[0], 0))
                .into_iter()
                .collect());
        }
        let mut reached = Vec::new();
        for (k, run) in rim.iter().enumerate() {
            if near(self, &corners[&run.ends[0]]) {
                reached.push(Reach::Corner(run.ends[0], k));
            } else if cuts && let Some(halves) = self.cut_arc(frame, run, u, way, corners)? {
                reached.push(Reach::Cut(k, halves));
            }
        }
        Ok(reached)
    }

    /// The rim from the place the seam reaches it, its cut arc written.
    fn turned(&mut self, mut rim: Vec<Run>, reach: Reach) -> Result<Vec<Run>, IgesError> {
        match reach {
            Reach::Corner(_, k) => rim.rotate_left(k),
            Reach::Cut(k, halves) => {
                let halves = self.write_cut(&rim[k], halves)?;
                rim.splice(k..=k, halves);
                rim.rotate_left(k + 1);
            }
        }
        Ok(rim)
    }

    /// The two parts of an arc that the generator at `u` crosses, before
    /// anything is written. The corner between them is `End::Cut`.
    fn cut_arc(
        &mut self,
        frame: &Axial,
        run: &Run,
        u: &Rational,
        way: &[Rational; 3],
        corners: &mut BTreeMap<End, Corner>,
    ) -> Result<Option<[Run; 2]>, IgesError> {
        let Of::Edge(id) = run.of else {
            return Ok(None);
        };
        // A ring, an arc that is written and one shared with another unrolled
        // face stay whole.
        if run.turn.is_zero()
            || self.model.edge(id).start.is_none()
            || self.edges.contains_key(&id)
            || self.between.contains(&id)
        {
            return Ok(None);
        }
        let a = &corners[&run.ends[0]];
        let forwards = run.turn.sign() == Sign::Positive;
        let past = if forwards {
            wrapped(&(u - &a.u))
        } else {
            wrapped(&(&a.u - u))
        };
        if past.is_zero() || past >= run.turn.abs() {
            return Ok(None);
        }
        let curve = self.model.geom().curve(self.model.edge(id).curve);
        let Curve::Circle(circle) = curve.clone() else {
            return Ok(None);
        };
        let radius = a.radius.clone();
        let Some((point, corner)) = self.on_ring(frame, &circle, way, &radius)? else {
            return Ok(None);
        };
        let p = self.position(&point)?;
        corners.insert(End::Cut(id), corner);
        self.cut_points.insert(id, p);
        let first = if forwards { past } else { -past };
        let second = &run.turn - &first;
        Ok(Some([
            Run {
                ends: [run.ends[0], End::Cut(id)],
                turn: first,
                ..run.clone()
            },
            Run {
                ends: [End::Cut(id), run.ends[1]],
                turn: second,
                ..run.clone()
            },
        ]))
    }

    /// Writes the two arcs of a cut edge and their vertex between them.
    fn write_cut(&mut self, run: &Run, halves: [Run; 2]) -> Result<[Run; 2], IgesError> {
        let Of::Edge(id) = run.of else {
            unreachable!("only an edge of the model is cut")
        };
        let edge = self.model.edge(id).clone();
        let Curve::Circle(circle) = self.model.geom().curve(edge.curve).clone() else {
            unreachable!("only an arc is cut")
        };
        let (Some(start), Some(end)) = (edge.start, edge.end) else {
            unreachable!("a cut arc has two ends")
        };
        let (start, end) = (self.vertex(start)?, self.vertex(end)?);
        let middle = self.cut_points.remove(&id).expect("a cut point");
        let middle = self.add_vertex(middle);
        self.added += 1;
        let same = edge.sense == Sense::Same;
        let mut rows = [[start, middle], [middle, end]].map(|[a, b]| (a, b));
        if !same {
            rows.reverse();
        }
        let mut written = [0; 2];
        for (row, (a, b)) in written.iter_mut().zip(rows) {
            let curve = self.circle(&circle, a, b, same)?;
            let (from, to) = if same { (a, b) } else { (b, a) };
            *row = self.edge_rows.len() / 5 + 1;
            self.edge_rows.extend([
                curve.into(),
                self.vertex_list.into(),
                from.into(),
                self.vertex_list.into(),
                to.into(),
            ]);
        }
        self.seams += 1;
        self.cut.insert(id, written);
        // In the loop's order: a use along the curve meets the first row first.
        if !run.orientation {
            written.reverse();
        }
        let [mut first, mut second] = halves;
        (first.of, second.of) = (Of::Row(written[0]), Of::Row(written[1]));
        Ok([first, second])
    }

    /// How far along the circle two corners' angles are from each other.
    fn apart(&self, a: &Corner, b: &Corner) -> Rational {
        let turn = wrapped(&(&a.u - &b.u));
        let turn = turn.clone().min(&whole() - &turn);
        &(&a.radius.clone().max(b.radius.clone()) * &turn) / &Rational::from_i64(50)
    }

    /// Whether an edge lies across or along the generator between two corners.
    fn blocked<'r>(
        &self,
        from: &Corner,
        to: &Corner,
        runs: impl Iterator<Item = &'r Run>,
        corners: &BTreeMap<End, Corner>,
    ) -> bool {
        let slack = self.slack();
        let low = from.height.clone().min(to.height.clone());
        let high = from.height.clone().max(to.height.clone());
        let mut runs = runs;
        runs.any(|run| {
            let [a, b] = run.ends.map(|end| &corners[&end]);
            if run.turn.is_zero() {
                self.apart(from, a) <= slack
                    && &a.height.clone().min(b.height.clone()) + &slack < high
                    && &a.height.clone().max(b.height.clone()) - &slack > low
            } else {
                if a.height <= &low + &slack || a.height >= &high - &slack {
                    return false;
                }
                let past = if run.turn.sign() == Sign::Positive {
                    wrapped(&(&from.u - &a.u))
                } else {
                    wrapped(&(&a.u - &from.u))
                };
                past < run.turn.abs()
            }
        })
    }

    /// Gives a ring its vertex on the generator `way` from the axis.
    fn move_ring(
        &mut self,
        frame: &Axial,
        ring: EdgeId,
        way: &[Rational; 3],
        corners: &mut BTreeMap<End, Corner>,
    ) -> Result<bool, IgesError> {
        let curve = self.model.geom().curve(self.model.edge(ring).curve);
        let Curve::Circle(circle) = curve.clone() else {
            return Ok(false);
        };
        let radius = corners[&End::Ring(ring)].radius.clone();
        let Some((start, corner)) = self.on_ring(frame, &circle, way, &radius)? else {
            return Ok(false);
        };
        self.starts.insert(ring, start);
        corners.insert(End::Ring(ring), corner);
        Ok(true)
    }

    /// The point of a circle about the axis, of the given radius, that lies
    /// `way` from the axis.
    fn on_ring(
        &mut self,
        frame: &Axial,
        circle: &Circle,
        way: &[Rational; 3],
        radius: &Rational,
    ) -> Result<Option<(Point3, Corner)>, IgesError> {
        // Only the way counts, so its length is taken to any close decimal.
        let length = self
            .dec
            .enclose_at(&Real::from(ex::dot(way, way)).sqrt(), 128)?;
        let (length, _) = length.mid().to_decimal_bounds(25);
        let length = Rational::parse(&length).expect("decimal from the number library");
        let reach = radius / &length;
        let [x, y, z] = std::array::from_fn(|i| ex::terminating(&(&way[i] * &reach)));
        let point: Point3 = circle
            .center
            .plus(&RVector3::new(x?.0, y?.0, z?.0).to_real());
        let p = self.position(&point)?;
        Ok(self.corner(frame, &p)?.map(|corner| (point, corner)))
    }

    /// The start or end vertex of an edge row, at place 2 or 4.
    fn row_vertex(&self, index: usize, place: usize) -> usize {
        let Value::Text(vertex) = &self.edge_rows[(index - 1) * 5 + place] else {
            unreachable!("an edge row names its vertices by number")
        };
        vertex.parse().expect("a vertex number")
    }

    /// The generator a seam runs along, as an edge of its own.
    fn seam_edge(&mut self, ends: [End; 2]) -> Result<usize, IgesError> {
        let mut at = [0; 2];
        for (index, end) in at.iter_mut().zip(ends) {
            *index = match end {
                End::Vertex(v) => self.vertex(v)?,
                End::Ring(ring) => {
                    let (edge, _) = self.edge(ring)?;
                    self.row_vertex(edge, 2)
                }
                // The first of the two rows ends at the cut.
                End::Cut(id) => self.row_vertex(self.cut[&id][0], 4),
            };
        }
        let [a, b] = at;
        let mut line = super::lengths(self.points[a - 1].clone());
        line.extend(super::lengths(self.points[b - 1].clone()));
        let curve = self.segment(line);
        let index = self.edge_rows.len() / 5 + 1;
        self.edge_rows.extend([
            curve.into(),
            self.vertex_list.into(),
            a.into(),
            self.vertex_list.into(),
            b.into(),
        ]);
        self.seams += 1;
        Ok(index)
    }

    /// A straight type 126 curve over [0,1].
    fn segment(&mut self, ends: Vec<Value>) -> usize {
        let mut values = Self::segment_head();
        values.extend(ends);
        values.extend([text(0), text(1), text(0), text(0), text(0)]);
        self.graph.add(126, 0, values)
    }

    fn segment_head() -> Vec<Value> {
        [1, 1, 0, 0, 1, 0, 0, 0, 1, 1, 1, 1]
            .into_iter()
            .map(|n: usize| text(n))
            .collect()
    }

    /// One wire from the angle `u` of its first corner.
    fn wire(
        &mut self,
        corners: &BTreeMap<End, Corner>,
        runs: Vec<Run>,
        mut u: Rational,
    ) -> Result<usize, IgesError> {
        let mut values = vec![runs.len().into()];
        for run in runs {
            let index = match run.of {
                Of::Edge(id) => self.edge(id)?.0,
                Of::Row(index) => index,
            };
            let [a, b] = run.ends.map(|end| &corners[&end]);
            let range = if run.turn.is_zero() {
                // The same bounded [0,1] range for the 3D generator and its
                // pcurve, including reversed uses.
                let Value::Text(curve) = &self.edge_rows[(index - 1) * 5] else {
                    unreachable!("an edge row names its curve by number")
                };
                let curve = curve.parse::<usize>().expect("a curve number");
                let entity = &mut self.graph.entities[(curve - 1) / 2];
                if entity.kind == 110 {
                    let mut segment = Self::segment_head();
                    segment.append(&mut entity.values);
                    segment.extend([text(0), text(1), text(0), text(0), text(0)]);
                    entity.kind = 126;
                    entity.values = segment;
                }
                Rational::one()
            } else {
                let exact = Ball::pi_checked(160, self.dec)?
                    * Ball::from_rational(&(&run.turn.abs() / &Rational::from_i64(180)), 160);
                let (t, _) = exact.mid().to_decimal_bounds(17);
                let t = Rational::parse(&t).expect("decimal from the number library");
                let error = (&t - &exact.lo()).abs().max((&t - &exact.hi()).abs());
                self.parameter_error = self.parameter_error.clone().max(&self.bound * &error);
                t
            };
            let next = &u + &run.turn;
            let end = ex::decimal(&range)?;
            // Parameter curves follow the loop's direction (IGES 508).
            let pcurve = self.graph.add(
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
                    text(ex::decimal(&u)?),
                    Value::Length(a.v.clone()),
                    text(0),
                    text(ex::decimal(&next)?),
                    Value::Length(b.v.clone()),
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
                usize::from(run.orientation).into(),
                1usize.into(),
                1usize.into(),
                pcurve.into(),
            ]);
            u = next;
        }
        Ok(self.graph.add(508, 1, values))
    }
}
