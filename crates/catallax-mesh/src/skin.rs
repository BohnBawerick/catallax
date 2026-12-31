//! The boundary of a body of the model as points and outward normals in binary64. For
//! readers of shape such as feature recognition: nothing here is proved, and nothing is
//! drawn.

use catallax_numbers::{Decider, Refusal};
use catallax_shapes::binary64::{CurveForm, Round, SurfaceForm};
use catallax_topology::{
    BodyId, BodyKind, CoedgeId, EdgeId, FaceId, Loop, Model, Sense, TraceForm,
};

use std::collections::BTreeMap;

use crate::float::{
    evaluate::{add, cross, dot, norm, scale, sub, unit},
    traced_edge,
};
use crate::preview::{
    chart::{Chart, SAME_MM, follow_feet, unrolled},
    mm, optional,
};

type Xyz = [f64; 3];

/// How far a wall may be from a true cylinder or cone, as a share of its
/// radius: a spline that stands for one is written to about this.
const ROUND: f64 = 1e-3;
/// How far a wall's normals may lean from the one angle a cone has.
const SLANT: f64 = 1e-3;

/// The chords along each smooth piece of an edge.
const CHORDS: usize = 4;
/// The least chords along an edge that is neither a line nor a part of an ellipse.
const LEAST: usize = 16;
/// The most chords along any edge, but for one with more smooth pieces than that.
const MOST: usize = 1024;
/// How near its curve an edge is followed that is known only as where faces meet.
const TRACED_MM: f64 = 0.05;

/// The boundary of one body.
#[derive(Clone, Debug)]
pub struct Skin {
    /// Points along each edge, in millimetres. An edge that could not be read has none.
    pub edges: Vec<Vec<Xyz>>,
    /// The faces that could be read.
    pub faces: Vec<SkinFace>,
    /// The faces that could not.
    pub unread: Vec<FaceId>,
    /// For each shell, whether it bounds a hollow inside the material. Such a
    /// shell has no way in from outside.
    pub hollows: Vec<bool>,
}

/// One face.
#[derive(Clone, Debug)]
pub struct SkinFace {
    /// The model's face.
    pub face: FaceId,
    /// The cylinder or cone it lies on, whatever form the body keeps it in.
    pub wall: Option<Wall>,
    /// Index into [`Skin::hollows`].
    pub shell: usize,
    /// Every use of an edge in its boundaries. A seam is there twice.
    pub uses: Vec<SkinUse>,
}

/// One use of an edge by a face.
#[derive(Clone, Debug)]
pub struct SkinUse {
    /// Index into [`Skin::edges`].
    pub edge: usize,
    /// Whether the boundary runs along the edge. With the normal up, the face
    /// is to its left.
    pub forward: bool,
    /// The unit normal out of the material at each of the edge's points, in
    /// the order of those points. Zero where the surface has none.
    pub normals: Vec<Xyz>,
}

/// A circular cylinder or cone.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Wall {
    /// A point of the axis.
    pub point: Xyz,
    /// Unit direction of the axis.
    pub axis: Xyz,
    /// The radius at the point. On a cone it can be zero or less.
    pub radius: f64,
    /// Radius gained for each millimetre along the axis; zero on a cylinder.
    pub slope: f64,
}

impl Wall {
    /// How far along the axis a position is, and the vector to it from there.
    pub fn split(&self, position: Xyz) -> (f64, Xyz) {
        let from = sub(position, self.point);
        let along = dot(from, self.axis);
        (along, sub(from, scale(self.axis, along)))
    }

    /// The radius at a distance along the axis.
    pub fn radius_at(&self, along: f64) -> f64 {
        self.radius + self.slope * along
    }

    /// The cylinder or cone through points with the given unit normals, or
    /// `None` when they lie on neither.
    ///
    /// The normals of such a wall all make one angle with its axis, so their
    /// ends lie on a circle about it. The widest triangle in that circle gives
    /// the axis. Each point less its radius along its normal is then a point
    /// of the axis, which gives the radius and the place.
    pub fn through(samples: &[(Xyz, Xyz)]) -> Option<Self> {
        let first = samples.first()?.1;
        let widest = |size: &dyn Fn(Xyz) -> f64| {
            samples
                .iter()
                .max_by(|a, b| size(a.1).total_cmp(&size(b.1)))
                .copied()
        };
        let second = widest(&|n| norm(sub(n, first)))?;
        let across = sub(second.1, first);
        let third = widest(&|n| norm(cross(across, sub(n, first))))?;
        let square = cross(across, sub(third.1, first));
        if norm(across) < 0.05 || norm(square) < 1e-5 {
            return None;
        }
        let axis = unit(square)?;
        let lean = dot(first, axis);
        let flat = libm::sqrt(1.0 - lean * lean);
        if flat < 0.05
            || samples
                .iter()
                .any(|(_, n)| (dot(*n, axis) - lean).abs() > SLANT)
        {
            return None;
        }
        // With s the side the material is on and m the unit normal across the
        // axis, a point is C + s r(z) m, and s r(z) = R - (lean / flat) z.
        let gain = -lean / flat;
        let read = |(p, n): (Xyz, Xyz)| {
            let along = dot(p, axis);
            let level = sub(p, scale(axis, along));
            let m = scale(sub(n, scale(axis, dot(n, axis))), 1.0 / flat);
            (along, m, sub(level, scale(m, gain * along)))
        };
        let (_, m0, q0) = read(samples[0]);
        let (_, m1, q1) = read(second);
        let apart = sub(m1, m0);
        let signed = dot(sub(q1, q0), apart) / dot(apart, apart);
        let count = samples.len() as f64;
        let mut point = [0.0; 3];
        for &sample in samples {
            let (_, m, q) = read(sample);
            point = add(point, scale(sub(q, scale(m, signed)), 1.0 / count));
        }
        let (mut most, mut sum) = (0.0_f64, 0.0);
        for &sample in samples {
            let local = signed + gain * read(sample).0;
            most = most.max(local.abs());
            sum += local;
        }
        let fits = samples.iter().all(|&sample| {
            let (_, m, q) = read(sample);
            norm(sub(sub(q, scale(m, signed)), point)) <= ROUND * most
        });
        if !fits || !most.is_finite() || most <= 0.0 {
            return None;
        }
        let side = if sum < 0.0 { -1.0 } else { 1.0 };
        Some(if gain.abs() < SLANT {
            Self {
                point,
                axis,
                radius: side * sum / count,
                slope: 0.0,
            }
        } else {
            Self {
                point,
                axis,
                radius: side * signed,
                slope: side * gain,
            }
        })
    }
}

/// The boundary of a body in a model, exact or within a tolerance. A face that cannot
/// be read is named and the others stay.
pub fn skin_body(model: &Model, body: BodyId, dec: &mut Decider) -> Result<Skin, Refusal> {
    let ids = model.edges_of_body(body);
    let numbers: BTreeMap<EdgeId, usize> = ids.iter().copied().zip(0..).collect();
    let mut rows = Vec::with_capacity(ids.len());
    for id in ids {
        dec.check_deadline()?;
        rows.push(optional(Row::of(model, id, dec))?.unwrap_or_default());
    }
    let (mut faces, mut unread, mut hollows) = (Vec::new(), Vec::new(), Vec::new());
    let solid = model.body(body).kind == BodyKind::Solid;
    for lump in &model.body(body).lumps {
        // A piece's outer shell comes first, then its hollows. The shells of a sheet
        // enclose nothing.
        for (place, shell) in model.lump(*lump).shells.iter().enumerate() {
            for face in &model.shell(*shell).faces {
                match optional(read_face(model, *face, (&numbers, &rows), dec))?.flatten() {
                    Some((wall, uses)) => faces.push(SkinFace {
                        face: *face,
                        wall,
                        shell: hollows.len(),
                        uses,
                    }),
                    None => unread.push(*face),
                }
            }
            hollows.push(solid && place > 0);
        }
    }
    Ok(Skin {
        edges: rows.into_iter().map(|row| row.points).collect(),
        faces,
        unread,
        hollows,
    })
}

/// An edge as its faces read it.
#[derive(Default)]
struct Row {
    points: Vec<Xyz>,
    /// How far along the edge each point is: by the curve's parameter, or where the
    /// curve has none by the length of the chords.
    along: Vec<f64>,
    /// The curve's parameters at the ends of the edge, lower one first.
    range: Option<[f64; 2]>,
    /// How far a point of it may be from its faces.
    tolerance: f64,
}

impl Row {
    fn of(model: &Model, id: EdgeId, dec: &mut Decider) -> Result<Self, Refusal> {
        let edge = model.edge(id);
        let ends = [edge.start, edge.end];
        let tolerance = (ends.into_iter().flatten())
            .map(|vertex| mm(model.vertex(vertex).tolerance.as_ref()))
            .fold(mm(edge.tolerance.as_ref()), f64::max);
        let Some((form, range)) = model.edge_span(id, dec)? else {
            let points = traced_edge(model, id, TRACED_MM).unwrap_or_default();
            let mut length = 0.0;
            let along = (0..points.len())
                .map(|at| {
                    length += norm(sub(points[at], points[at.saturating_sub(1)]));
                    length
                })
                .collect();
            return Ok(Self {
                points,
                along,
                range: None,
                tolerance,
            });
        };
        let mut along = sampled(form, range);
        if edge.sense == Sense::Reversed {
            along.reverse();
        }
        let points = match (form, ends) {
            (CurveForm::Line(..), [Some(start), Some(end)]) => {
                let from = model.corner_place(start, dec)?;
                let way = sub(model.corner_place(end, dec)?, from);
                let [first, last] = [along[0], along[along.len() - 1]];
                let part = |t: &f64| (t - first) / (last - first);
                (along.iter())
                    .map(|t| add(from, scale(way, part(t))))
                    .collect()
            }
            _ => along.iter().map(|t| form.point(*t)).collect(),
        };
        Ok(Self {
            points,
            along,
            range: Some(range),
            tolerance,
        })
    }
}

/// The parameters at which an edge is read: some on each smooth piece of its curve.
fn sampled(form: &CurveForm, range: [f64; 2]) -> Vec<f64> {
    let breaks = form.breaks(range);
    let pieces = breaks.len().saturating_sub(1).max(1);
    let least = match form {
        CurveForm::Line(..) | CurveForm::Conic(..) => CHORDS,
        CurveForm::Spline(..) | CurveForm::Offset(..) => LEAST,
    };
    let chords = (CHORDS * pieces).clamp(least, MOST).div_ceil(pieces);
    let mut out = vec![range[0]];
    for piece in breaks.windows(2) {
        let step = (piece[1] - piece[0]) / chords as f64;
        out.extend((1..chords).map(|k| piece[0] + step * k as f64));
        out.push(piece[1]);
    }
    out
}

/// The wall a face lies on, and its uses of the edges.
type Boundary = (Option<Wall>, Vec<SkinUse>);

/// Reads the boundary of a face. `None` where an edge of it could
/// not be read.
fn read_face(
    model: &Model,
    id: FaceId,
    (numbers, rows): (&BTreeMap<EdgeId, usize>, &[Row]),
    dec: &mut Decider,
) -> Result<Option<Boundary>, Refusal> {
    dec.check_deadline()?;
    let face = model.face(id);
    let form = model.geom().surface_form(face.surface, dec)?;
    let mut loops: Vec<Vec<(CoedgeId, usize)>> = Vec::with_capacity(face.loops.len());
    for ring in &face.loops {
        if let Loop::Coedges(uses) = model.loop_(*ring) {
            let numbered = uses
                .iter()
                .map(|id| (*id, numbers[&model.coedge(*id).edge]));
            loops.push(numbered.collect());
        }
    }
    let used = || loops.iter().flatten().map(|(_, edge)| &rows[*edge]);
    if used().any(|row| row.points.len() < 2) {
        return Ok(None);
    }
    let tolerance = used().map(|row| row.tolerance).fold(SAME_MM, f64::max);
    let edges = loops.iter().flatten().map(|(id, edge)| {
        let mut points = rows[*edge].points.clone();
        if model.coedge(*id).sense == Sense::Reversed {
            points.reverse();
        }
        points
    });
    let edges: Vec<Vec<Xyz>> = edges.collect();
    let chart = Chart::new(form, tolerance, (face.sense, &edges), dec)?;
    let turn = if face.sense == Sense::Same { 1.0 } else { -1.0 };
    let normal = |uv| {
        let normal = form.normal(chart.wrap(uv));
        normal.map_or([0.0; 3], |normal| scale(normal, turn))
    };
    let mut uses = Vec::new();
    let mut places: Vec<[f64; 2]> = Vec::new();
    for ring in &loops {
        for ((id, edge), feet) in ring.iter().zip(feet_of(model, &chart, ring, rows, dec)?) {
            uses.push(SkinUse {
                edge: *edge,
                forward: model.coedge(*id).sense == Sense::Same,
                normals: feet.iter().map(|uv| normal(*uv)).collect(),
            });
            places.extend(feet);
        }
    }
    let wall = match form {
        SurfaceForm::Round(frame, Round::Cylinder(radius)) => Some(Wall {
            point: frame.o,
            axis: frame.z,
            radius: *radius,
            slope: 0.0,
        }),
        SurfaceForm::Round(frame, Round::Cone { r, slope }) => Some(Wall {
            point: frame.o,
            axis: frame.z,
            radius: *r,
            slope: *slope,
        }),
        SurfaceForm::Round(_, Round::Plane | Round::Sphere(_) | Round::Torus { .. }) => None,
        _ => {
            let mut reach = Reach::default();
            let mut last = None;
            for uv in &places {
                let uv = unrolled(chart.periods(), *uv, last.unwrap_or(*uv));
                reach.take(uv);
                last = Some(uv);
            }
            places.extend(reach.or(chart.whole()).inner());
            fitted(
                (places.into_iter())
                    .map(|uv| (form.point(chart.wrap(uv)), normal(uv)))
                    .collect(),
            )
        }
    };
    Ok(Some((wall, uses)))
}

/// Where the points of each edge of a loop are on a face, by the stored copy of the edge
/// there or by their own feet.
fn feet_of(
    model: &Model,
    chart: &Chart<'_>,
    ring: &[(CoedgeId, usize)],
    rows: &[Row],
    dec: &mut Decider,
) -> Result<Vec<Vec<[f64; 2]>>, Refusal> {
    let mut traces = Vec::with_capacity(ring.len());
    for (id, edge) in ring {
        traces.push(match (model.trace(*id), rows[*edge].range) {
            (Some(trace), Some(range)) => Some(TraceForm::of(trace, range, dec)?),
            _ => None,
        });
    }
    let mut feet: Vec<Vec<Option<[f64; 2]>>> = (ring.iter())
        .map(|(_, edge)| vec![None; rows[*edge].points.len()])
        .collect();
    let travelled = ring.iter().map(|(id, edge)| {
        let samples = (rows[*edge].along.iter().enumerate()).map(|(at, along)| (*along, at));
        if model.coedge(*id).sense == Sense::Same {
            samples.collect()
        } else {
            samples.rev().collect::<Vec<_>>()
        }
    });
    let read = |usage: usize, (along, at): (f64, usize), near, dec: &mut Decider| {
        if let Some(known) = feet[usage][at] {
            return Ok(known);
        }
        let uv = match &traces[usage] {
            Some(trace) => trace.at(along)[0],
            None => {
                let row = &rows[ring[usage].1];
                let missed = 2.0 * row.tolerance + SAME_MM;
                chart.foot(row.points[at], near, missed, dec)?.0
            }
        };
        feet[usage][at] = Some(uv);
        Ok(uv)
    };
    follow_feet(chart, travelled, read, dec)?;
    Ok((feet.into_iter())
        .map(|row| row.into_iter().flatten().collect())
        .collect())
}

/// The part of a chart a face's boundary spans.
struct Reach([[f64; 2]; 2]);

impl Default for Reach {
    fn default() -> Self {
        Self([[f64::INFINITY, f64::NEG_INFINITY]; 2])
    }
}

impl Reach {
    fn take(&mut self, uv: [f64; 2]) {
        for (range, value) in self.0.iter_mut().zip(uv) {
            *range = [range[0].min(value), range[1].max(value)];
        }
    }

    /// The same, with the whole of an axis the boundary only names one place
    /// on, as a rim recorded by its two ends does.
    fn or(mut self, whole: [Option<[f64; 2]>; 2]) -> Self {
        for (range, whole) in self.0.iter_mut().zip(whole) {
            if let Some([low, high]) = whole
                && range[1] - range[0] <= 1e-6 * (high - low)
            {
                *range = [low, high];
            }
        }
        self
    }

    /// A few places spread over it, none on its border.
    fn inner(self) -> impl Iterator<Item = [f64; 2]> {
        let place =
            |[low, high]: [f64; 2], step: u32| low + (high - low) * (f64::from(step) + 0.5) / 4.0;
        (0..16_u32).map(move |i| [place(self.0[0], i % 4), place(self.0[1], i / 4)])
    }
}

/// The wall through places of a face, beside its edges and a few between, with
/// the normals there. They are the surface's own: an edge can lie off it by the
/// body's tolerance, which on a small hole is more than a wall may be.
fn fitted(mut places: Vec<(Xyz, Xyz)>) -> Option<Wall> {
    places.retain(|(_, normal)| dot(*normal, *normal) > 0.5);
    Wall::through(&places)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Points of a wall about a tilted axis off the origin, over part of a turn.
    fn wall(slope: f64, inward: bool, turn: f64) -> Vec<(Xyz, Xyz)> {
        let axis = unit([1.0, 2.0, 2.0]).unwrap();
        let x = unit(cross(axis, [0.0, 0.0, 1.0])).unwrap();
        let y = cross(axis, x);
        let mut samples = Vec::new();
        for i in 0..12 {
            for z in [0.0, 3.0] {
                let (s, c) = libm::sincos(turn * f64::from(i) / 11.0);
                let round = add(scale(x, c), scale(y, s));
                let point = add(scale(round, 4.0 + slope * z), scale(axis, z));
                let out = unit(sub(round, scale(axis, slope))).unwrap();
                samples.push((
                    add(point, [20.0, -7.0, 5.0]),
                    if inward { scale(out, -1.0) } else { out },
                ));
            }
        }
        samples
    }

    #[test]
    fn a_wall_is_read_from_its_points_and_normals() {
        for slope in [0.0, 0.2, -1.0] {
            for inward in [false, true] {
                for turn in [1.0, 6.2] {
                    let found = Wall::through(&wall(slope, inward, turn)).unwrap();
                    let (along, off) = found.split([20.0, -7.0, 5.0]);
                    assert!(norm(off) < 1e-6, "{slope} {inward} {turn}: {found:?}");
                    assert!((found.radius_at(along) - 4.0).abs() < 1e-6, "{found:?}");
                    let gain = found.slope * dot(found.axis, unit([1.0, 2.0, 2.0]).unwrap());
                    assert!((gain - slope).abs() < 1e-6, "{found:?}");
                }
            }
        }
    }

    #[test]
    fn a_plane_a_ball_and_a_barrel_are_no_wall() {
        let flat: Vec<_> = (0..9)
            .map(|i| ([f64::from(i % 3), f64::from(i / 3), 0.0], [0.0, 0.0, 1.0]))
            .collect();
        assert_eq!(Wall::through(&flat), None);
        let ball: Vec<_> = (0..40)
            .map(|i| {
                let (s, c) = libm::sincos(f64::from(i));
                let z = f64::from(i % 5) * 0.2 - 0.4;
                let r = libm::sqrt(1.0 - z * z);
                ([r * c, r * s, z], [r * c, r * s, z])
            })
            .collect();
        assert_eq!(Wall::through(&ball), None);
        let mut barrel = wall(0.0, false, 6.2);
        let middle = barrel[4];
        barrel.push((add(middle.0, scale(middle.1, 0.1)), middle.1));
        assert_eq!(Wall::through(&barrel), None);
    }
}
