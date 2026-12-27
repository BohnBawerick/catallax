//! A body's boundary as points and outward normals in binary64, one form for
//! exact, numerical and tolerant bodies. For readers of shape such as feature
//! recognition: nothing here is proved, and nothing is drawn.

use catallax_import::tolerant::admission::TolerantImport;
use catallax_numbers::{Decider, Refusal};
use catallax_topology::{BodyId, FaceId, Model, numerical::NumericalBody};

use crate::float::{
    DisplayDescription, DisplayOptions, DisplaySurface, describe_numerical_body, describe_readable,
    evaluate::{Projector, add, cross, dot, norm, scale, sub, unit},
};

type Xyz = [f64; 3];

/// How far a wall may be from a true cylinder or cone, as a share of its
/// radius: a spline that stands for one is written to about this.
const ROUND: f64 = 1e-3;
/// How far a wall's normals may lean from the one angle a cone has.
const SLANT: f64 = 1e-3;

/// The boundary of one body.
#[derive(Clone, Debug)]
pub struct Skin<F = FaceId> {
    /// World-space origin in millimetres. Every position is relative to it.
    pub origin: Xyz,
    /// Points along each edge. An edge that could not be read has none.
    pub edges: Vec<Vec<Xyz>>,
    /// The faces that could be read.
    pub faces: Vec<SkinFace<F>>,
    /// The faces that could not.
    pub unread: Vec<F>,
}

/// One face.
#[derive(Clone, Debug)]
pub struct SkinFace<F = FaceId> {
    /// Its name in the body.
    pub face: F,
    /// The cylinder or cone it lies on, whatever form the body keeps it in.
    pub wall: Option<Wall>,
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
    /// the order of those points. Zero where the surface has none, and on a
    /// face that is neither a wall nor beside one, where it may not be sought.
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

/// The boundary of a body in a model, exact or with recorded tolerances. A
/// face that cannot be read is named and the others stay.
pub fn skin_body(model: &Model, body: BodyId) -> Result<Skin, Refusal> {
    let mut unread = Vec::new();
    let description = describe_readable(model, body, &DisplayOptions::default(), &mut unread)?;
    let mut skin = from_description(description);
    skin.unread.extend(unread.into_iter().map(|(face, _)| face));
    Ok(skin)
}

/// The boundary of a numerical body, by its own face keys.
pub fn skin_numerical_body(body: &NumericalBody) -> Result<Skin<String>, Refusal> {
    Ok(from_description(describe_numerical_body(
        body,
        &DisplayOptions::default(),
    )?))
}

/// The boundary of a tolerant body of an opened STEP file, by the names its
/// faces have there.
pub fn skin_tolerant_body(
    import: &TolerantImport,
    index: usize,
    dec: &mut Decider,
) -> Result<Skin<String>, Refusal> {
    crate::preview::tolerant_skin(import, index, dec)
}

fn from_description<F, E>(description: DisplayDescription<F, E>) -> Skin<F> {
    let edges: Vec<Vec<Xyz>> = description.edges.into_iter().map(|e| e.points).collect();
    let mut skin = Skin {
        origin: description.origin,
        edges,
        faces: Vec::with_capacity(description.faces.len()),
        unread: Vec::new(),
    };
    for face in description.faces {
        let Some(mut chart) = Projector::new(&face.surface, None) else {
            skin.unread.push(face.face);
            continue;
        };
        let turn = if face.reversed { -1.0 } else { 1.0 };
        let mut at = |uv: [f64; 2]| {
            let uv = chart.canonical(uv);
            let (position, [du, dv]) = chart.jet(uv);
            let normal = unit(cross(du, dv)).map_or([0.0; 3], |n| scale(n, turn));
            (position, normal)
        };
        let mut uses = Vec::new();
        let mut reach = Reach::default();
        for usage in face.loops.iter().flat_map(|boundary| &boundary.uses) {
            let mut normals = vec![[0.0; 3]; skin.edges[usage.edge].len()];
            for sample in &usage.samples {
                normals[sample.point] = at(sample.uv).1;
                reach.take(sample.uv);
            }
            uses.push(SkinUse {
                edge: usage.edge,
                forward: usage.samples.first().is_none_or(|sample| sample.point == 0),
                normals,
            });
        }
        let wall = match &face.surface {
            DisplaySurface::Cylinder { frame, radius } => Some(Wall {
                point: frame.origin,
                axis: frame.z,
                radius: *radius,
                slope: 0.0,
            }),
            DisplaySurface::Cone { frame, slope } => Some(Wall {
                point: frame.origin,
                axis: frame.z,
                radius: 0.0,
                slope: *slope,
            }),
            DisplaySurface::BSpline(_) | DisplaySurface::EllipticCylinder { .. } => {
                let inner: Vec<_> = reach.inner().map(&mut at).collect();
                fitted(&skin.edges, &uses, inner)
            }
            _ => None,
        };
        skin.faces.push(SkinFace {
            face: face.face,
            wall,
            uses,
        });
    }
    skin
}

/// The part of a chart a face's boundary spans.
pub(crate) struct Reach([[f64; 2]; 2]);

impl Default for Reach {
    fn default() -> Self {
        Self([[f64::INFINITY, f64::NEG_INFINITY]; 2])
    }
}

impl Reach {
    pub(crate) fn take(&mut self, uv: [f64; 2]) {
        for (range, value) in self.0.iter_mut().zip(uv) {
            *range = [range[0].min(value), range[1].max(value)];
        }
    }

    /// The same, with the whole of an axis the boundary only names one place
    /// on, as a rim recorded by its two ends does.
    pub(crate) fn or(mut self, whole: [Option<[f64; 2]>; 2]) -> Self {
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
    pub(crate) fn inner(self) -> impl Iterator<Item = [f64; 2]> {
        let place =
            |[low, high]: [f64; 2], step: u32| low + (high - low) * (f64::from(step) + 0.5) / 4.0;
        (0..16_u32).map(move |i| [place(self.0[0], i % 4), place(self.0[1], i / 4)])
    }
}

/// The wall through a face's boundary and a few points between.
pub(crate) fn fitted(edges: &[Vec<Xyz>], uses: &[SkinUse], inner: Vec<(Xyz, Xyz)>) -> Option<Wall> {
    let mut samples = inner;
    for usage in uses {
        samples.extend(
            edges[usage.edge]
                .iter()
                .copied()
                .zip(usage.normals.iter().copied()),
        );
    }
    samples.retain(|(_, normal)| dot(*normal, *normal) > 0.5);
    Wall::through(&samples)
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
