//! A binary64 solid as the shapes IGES has.

use std::sync::Arc;

use catallax_iges::tolerant as iges;
use catallax_numbers::{Decider, Refusal};
use catallax_recipe::Role;
use catallax_topology::FaceStyle;

use super::geom::{Curve, Frame, Patch, Spline, Surface, V, along, dist, sub};
use super::outline::reaches_tip;
use super::solid::{Read, Solid, Use};
use super::taken::seams;
use super::write::{CLOSE, Trace, longer_or_own, lumps, outer_loop, paths, ready, surface_written};

/// The solid as one IGES body, and the widest gap in it as written, in
/// millimetres. `style` gives a face's style by its name.
pub(crate) fn body(
    solid: &Solid,
    name: Option<String>,
    style: &dyn Fn(&str) -> Option<FaceStyle>,
    dec: &mut Decider,
) -> Result<(iges::Body, f64), Refusal> {
    longer_or_own(solid, dec, |solid, dec| {
        shaped(solid, name.clone(), style, dec)
    })
}

/// [`body`], with the patches that the solid has.
fn shaped(
    solid: &Solid,
    name: Option<String>,
    style: &dyn Fn(&str) -> Option<FaceStyle>,
    dec: &mut Decider,
) -> Result<(iges::Body, f64), Refusal> {
    let mut solid = solid.clone();
    for i in 0..solid.faces.len() {
        if let Surface::Revolution { curve, f, range } = surface_written(&solid, i) {
            let patch = Surface::Patch(turned(&curve.spline(range), &f));
            solid.faces[i].surface = Arc::new(patch);
        }
        // OpenCASCADE takes both copies of a seam for one where a spline surface closes
        // in its second parameter, or its face looks against it. So each is written
        // closing in its first, and looking out.
        let face = &mut solid.faces[i];
        let Surface::Patch(patch) = &*face.surface else {
            continue;
        };
        let swap = patch.closed() == [false, true];
        if !swap && face.same {
            continue;
        }
        let mut patch = if swap { patch.swapped() } else { patch.clone() };
        if swap == face.same {
            patch = patch.backwards();
        }
        face.surface = Arc::new(Surface::Patch(patch));
        face.same = true;
    }
    seams(&mut solid, dec)?;
    // The boundaries and their paths are those of the STEP file. A reader that is
    // left to find a path itself takes the wrong side of a seam, or of a pole. Only
    // the face of a cone that goes up to the tip is left as it is, with no path: no
    // path ends for sure where such an edge does, and every reader knows the tip.
    let mut solid = ready(&solid, false, dec)?.0;
    for i in 0..solid.faces.len() {
        solid.faces[i].surface = Arc::new(surface_written(&solid, i));
    }
    // A path is over the parameters of its edge's curve as that is written.
    for e in &mut solid.edges {
        let same = matches!(&*e.curve, Curve::Line { .. } | Curve::Spline(_));
        if !same && e.curve.radius().is_none() {
            e.curve = Arc::new(Curve::Spline(e.curve.spline(e.range)));
        }
    }
    let read = Read::new(&solid, dec)?;
    let mut loops = Vec::with_capacity(solid.faces.len());
    for (i, face) in solid.faces.iter().enumerate() {
        let used = |u: &Use, path| iges::Use {
            edge: u.edge,
            forward: u.forward,
            path,
        };
        let plain = matches!(*face.surface, Surface::Plane(_)) || reaches_tip(&solid, i);
        loops.push(if plain {
            (face.loops.iter())
                .map(|row| row.iter().map(|u| used(u, None)).collect())
                .collect()
        } else {
            let found = paths(&solid, &read, i, &face.surface, CLOSE, dec)?;
            (face.loops.iter().zip(found))
                .map(|(row, found)| {
                    (row.iter().zip(found))
                        .map(|(u, (_, path))| {
                            used(u, Some(path.flat(&face.surface, solid.edges[u.edge].range)))
                        })
                        .collect()
                })
                .collect::<Vec<Vec<_>>>()
        });
    }
    let gap = widest_gap(&solid, dec)?;
    let shells = solid.shells();
    let solids = lumps(&solid, &shells, dec)?
        .into_iter()
        .map(|(outer, voids)| {
            std::iter::once(outer)
                .chain(voids)
                .map(|i| shells[i].clone())
                .collect()
        })
        .collect();
    // A plain line of IGES runs over its own length, and has no range to share with
    // a path. On a curved face it is a spline of two points, which has.
    let mut bare = vec![true; solid.edges.len()];
    for used in loops.iter().flatten().flatten() {
        bare[used.edge] &= used.path.is_none();
    }
    let edges = solid
        .edges
        .iter()
        .zip(bare)
        .map(|(e, bare)| {
            let curve = match &*e.curve {
                Curve::Line { .. } if bare => iges::Curve::Line(e.range.map(|t| e.curve.point(t))),
                other => match (other, other.radius()) {
                    (Curve::Ellipse { f, .. }, Some(radius)) => iges::Curve::Circle {
                        frame: frame(f),
                        radius,
                    },
                    _ => {
                        let s = other.spline(e.range);
                        iges::Curve::Spline {
                            degree: s.degree,
                            knots: s.knots,
                            controls: s.controls,
                            weights: s.weights,
                        }
                    }
                },
            };
            iges::Edge {
                curve,
                range: e.range,
                ends: e.ends,
            }
        })
        .collect();
    let faces = solid
        .faces
        .iter()
        .zip(loops)
        .enumerate()
        .map(|(i, (face, loops))| iges::Face {
            surface: match &*face.surface {
                Surface::Plane(f) => iges::Surface::Plane(frame(f)),
                Surface::Cylinder { f, r } => iges::Surface::Cylinder(frame(f), *r),
                Surface::Cone { f, r, slope } => {
                    iges::Surface::Cone(frame(f), *r, libm::atan(*slope))
                }
                Surface::Sphere { f, r } => iges::Surface::Sphere(frame(f), *r),
                Surface::Torus { f, major, minor } => {
                    iges::Surface::Torus(frame(f), *major, *minor)
                }
                Surface::Patch(p) => iges::Surface::Patch {
                    degree: p.degree,
                    knots: p.knots.clone(),
                    controls: p.controls.clone(),
                    weights: p.weights.clone(),
                },
                Surface::Revolution { .. } => unreachable!("written as a patch"),
            },
            outward: face.same,
            loops,
            outer: outer_loop(&solid, i),
            points: face.points.clone(),
            style: face.origins.first().and_then(|origin| match &origin.role {
                Role::Imported { key } => style(key),
                _ => None,
            }),
        })
        .collect();
    let body = iges::Body {
        name,
        vertices: solid.vertices.iter().map(|v| v.p).collect(),
        edges,
        faces,
        solids,
    };
    Ok((body, gap))
}

/// How far an edge's ends lie from its corners, and its points and a face's
/// lone corners from the face's surface. A file that keeps no tolerance on its
/// corners and edges can leave them farther off than the stored ones say.
fn widest_gap(solid: &Solid, dec: &mut Decider) -> Result<f64, Refusal> {
    let mut widest = 0.0f64;
    for edge in &solid.edges {
        dec.charge_work(2)?;
        for (t, v) in edge.range.into_iter().zip(edge.ends) {
            widest = widest.max(dist(edge.curve.point(t), solid.vertices[v].p));
        }
    }
    for face in &solid.faces {
        for &v in &face.points {
            dec.charge_work(1)?;
            let off = face.surface.foot(solid.vertices[v].p, None).signed;
            widest = widest.max(off.abs());
        }
        for u in face.loops.iter().flatten() {
            let edge = &solid.edges[u.edge];
            let mut near = None;
            for t in edge.curve.samples(edge.range) {
                dec.charge_work(8)?;
                let foot = face.surface.foot_after(edge.curve.point(t), near);
                widest = widest.max(foot.signed.abs());
                near = Some(foot.uv);
            }
        }
    }
    Ok(widest)
}

fn frame(f: &Frame) -> iges::Frame {
    iges::Frame {
        origin: f.o,
        x: f.x,
        y: f.y,
        z: f.z,
    }
}

/// A curve turned once round an axis, as four quarter arcs of rational
/// quadratics. The first direction is the angle.
pub(super) fn turned(curve: &Spline<3>, f: &Frame) -> Patch {
    let side = std::f64::consts::FRAC_1_SQRT_2;
    let quarter = std::f64::consts::FRAC_PI_2;
    let (mut controls, mut weights) = (Vec::new(), Vec::new());
    for k in 0..9 {
        // The corner between two quarters is the sum of their arms.
        let (c, s) = [
            (1.0, 0.0),
            (1.0, 1.0),
            (0.0, 1.0),
            (-1.0, 1.0),
            (-1.0, 0.0),
            (-1.0, -1.0),
            (0.0, -1.0),
            (1.0, -1.0),
            (1.0, 0.0),
        ][k];
        let own = if k % 2 == 0 { 1.0 } else { side };
        let turn = |p: &V| {
            let l = f.local(*p);
            f.point([l[0] * c - l[1] * s, l[0] * s + l[1] * c, l[2]])
        };
        controls.push(curve.controls.iter().map(turn).collect());
        weights.push(match &curve.weights {
            Some(w) => w.iter().map(|w| w * own).collect(),
            None => vec![own; curve.controls.len()],
        });
    }
    let mut knots = vec![0.0; 3];
    for k in 1..4 {
        knots.extend([f64::from(k) * quarter; 2]);
    }
    knots.extend([4.0 * quarter; 3]);
    Patch {
        degree: [2, curve.degree],
        knots: [knots, curve.knots.clone()],
        controls,
        weights: Some(weights),
        samples: Default::default(),
    }
}

impl Trace {
    /// The path over its edge's range in the parameters IGES gives the surface:
    /// degrees for angles, and the way along the slant of a cone. A ring's first
    /// parameter there is the angle round its tube, and the second the angle round its
    /// axis, backwards (IGES 5.3, entity 198).
    fn flat(self, surface: &Surface, [a, b]: [f64; 2]) -> iges::Path {
        let turn = 1f64.to_degrees();
        let scale = match surface {
            Surface::Cylinder { .. } => [turn, 1.0],
            Surface::Cone { slope, .. } => [turn, libm::sqrt(1.0 + slope * slope)],
            Surface::Sphere { .. } | Surface::Torus { .. } => [turn; 2],
            _ => [1.0; 2],
        };
        let mut path = match self {
            line @ Self::Line { .. } => iges::Path {
                degree: 1,
                knots: vec![a, a, b, b],
                controls: vec![line.at(a), line.at(b)],
            },
            Self::Fit(s) => iges::Path {
                degree: s.degree,
                knots: s.knots,
                controls: s.controls,
            },
        };
        for p in &mut path.controls {
            *p = [p[0] * scale[0], p[1] * scale[1]];
            if matches!(surface, Surface::Torus { .. }) {
                *p = [p[1], 360.0 - p[0]];
            }
        }
        path
    }
}

impl Curve {
    /// The curve over a range as a spline. A conic gives rational quadratics
    /// that pass the same points, at the same parameters where they join.
    fn spline(&self, range: [f64; 2]) -> Spline<3> {
        let [a, b] = range;
        let count = match self {
            Self::Spline(s) => return s.clone(),
            Self::Line { .. } => {
                return Spline {
                    degree: 1,
                    knots: vec![a, a, b, b],
                    controls: vec![self.point(a), self.point(b)],
                    weights: None,
                    kept: Default::default(),
                };
            }
            Self::Ellipse { .. } => (b - a) / std::f64::consts::FRAC_PI_2 - 1e-9,
            Self::Hyperbola { .. } => b - a,
            Self::Parabola { .. } => 1.0,
        };
        let count = count.ceil().max(1.0) as usize;
        // Where the end tangents of a piece meet, from its middle and half
        // its length, and the weight there.
        let corner = |m: f64, h: f64| {
            let away = |f: &Frame, w: f64| (along(f.o, sub(self.point(m), f.o), 1.0 / w), w);
            match self {
                Self::Ellipse { f, .. } => away(f, libm::cos(h)),
                Self::Hyperbola { f, .. } => away(f, libm::cosh(h)),
                Self::Parabola { f, focal } => (
                    f.point([focal * (m * m - h * h), 2.0 * focal * m, 0.0]),
                    1.0,
                ),
                _ => (self.point(m), 1.0),
            }
        };
        // The quotient of the last one can miss the end, and knots may not go back.
        let at = |k: usize| {
            if k == count {
                b
            } else {
                a + (b - a) * k as f64 / count as f64
            }
        };
        let mut knots = vec![a; 3];
        let mut controls = vec![self.point(a)];
        let mut weights = vec![1.0];
        for k in 1..=count {
            let (from, to) = (at(k - 1), at(k));
            let (p, w) = corner(0.5 * (from + to), 0.5 * (to - from));
            controls.extend([p, self.point(to)]);
            weights.extend([w, 1.0]);
            knots.extend([to; 2]);
        }
        knots.push(b);
        Spline {
            degree: 2,
            knots,
            controls,
            weights: Some(weights),
            kept: Default::default(),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::tolerant::edit::drill::{DrillBand, solid};
    use crate::tolerant::edit::geom::along;

    /// A corner off its faces that no stored tolerance tells of: the gap is
    /// read from what is written.
    #[test]
    fn a_gap_is_measured_where_no_tolerance_says_it() {
        let band = DrillBand {
            depth: [0.0, 8.0],
            radius: [3.0; 2],
            wall: Vec::new(),
            end: Vec::new(),
        };
        let mut rod = solid([0.0; 3], [0.0, 0.0, 1.0], &[band]).unwrap();
        rod.vertices[0].p = along(rod.vertices[0].p, [0.0, 0.0, 1.0], -0.003);
        let (_, gap) = body(&rod, None, &|_| None, &mut Decider::default()).unwrap();
        assert_eq!(rod.tolerance(), 0.0);
        assert!((gap - 0.003).abs() < 1e-9, "{gap}");
    }

    /// The last join of a hyperbola's spline is its very end. The quotient that gives
    /// the others is a rounding past it here, and OpenCASCADE crashes on such knots.
    #[test]
    fn a_split_conic_ends_at_its_range() {
        let f = Frame {
            o: [0.0; 3],
            x: [1.0, 0.0, 0.0],
            y: [0.0, 1.0, 0.0],
            z: [0.0, 0.0, 1.0],
        };
        let range = [-1.522079367463522, -2.4492935982940004e-16];
        assert!(range[0] + (range[1] - range[0]) * 2.0 / 2.0 > range[1]);
        let knots = Curve::Hyperbola { f, a: 4.0, b: 8.0 }.spline(range).knots;
        assert!(knots.is_sorted(), "{knots:?}");
        assert_eq!([knots[0], knots[knots.len() - 1]], range);
    }

    /// Every edge on a curved face has its path in the face's parameters, and at each
    /// parameter the path is where the edge's curve is as it is written: on a ball, a
    /// cone and an ellipsoid of splines at an angle, on a round cone cut along an
    /// ellipse, on the quarter rings of a rod 0.15 mm across and on a pin whose rims
    /// lie beside their faces, whole and hollow. A reader that finds the path itself
    /// takes the wrong side of a seam or a pole.
    #[test]
    fn the_paths_of_a_curved_face_are_its_edges() {
        use crate::tolerant::edit::EditSolid;
        use crate::tolerant::opened::open_step;
        let step = catallax_recipe::StepId::new("part").unwrap();
        let mut wrong = Vec::new();
        let mut checked = 0;
        for (name, bytes) in [
            (
                "a ball",
                &include_bytes!("../../../tests/fixtures/spline-ball-tilted-occt.step")[..],
            ),
            (
                "an ellipsoid",
                include_bytes!("../../../tests/fixtures/spline-ellipsoid-revolved-occt.step"),
            ),
            (
                "a cone",
                include_bytes!("../../../tests/fixtures/spline-cone-loose-occt.step"),
            ),
            (
                "a round cone cut across",
                include_bytes!("../../../tests/fixtures/cut-cone-5-digit-axes.step"),
            ),
            (
                "a tiny rod with rounded rims",
                include_bytes!("../../../tests/fixtures/rounded-rod-tiny-occt.step"),
            ),
            (
                // Its rims are up to 0.005 mm beside their faces.
                "a pin with a rounded end and 4 digit axes",
                include_bytes!("../../../tests/fixtures/rounded-pin-4-digit-axes.step"),
            ),
            (
                // The round is a spline surface in IGES, and a rim runs past its seam.
                "a pin with a wide round and 5 digit axes",
                include_bytes!(
                    "../../../tests/fixtures/pin-round-wider-than-its-flat-5-digit-axes.step"
                ),
            ),
        ] {
            let dec = &mut Decider::default();
            let sha256 = crate::sha256_hex(bytes);
            let opened = open_step(bytes, &sha256, &step, Default::default(), dec).unwrap();
            let whole = EditSolid::of_opened(&opened, &step, None, dec).unwrap();
            let size = whole.bounds(dec).unwrap();
            let wall = 0.05 * dist(size[0], size[1]);
            let hollow = whole.shell(&[], wall, &step, dec);
            let hollow = hollow.map(|hollow| ("hollow", hollow));
            for (kind, solid) in std::iter::once(("whole", whole)).chain(hollow) {
                let (body, gap) = body(&solid.solid, None, &|_| None, dec).unwrap();
                for face in &body.faces {
                    let turn = 1f64.to_degrees();
                    let at = |f: &iges::Frame| Frame {
                        o: f.origin,
                        x: f.x,
                        y: f.y,
                        z: f.z,
                    };
                    let (surface, unit) = match &face.surface {
                        iges::Surface::Plane(_) => continue,
                        iges::Surface::Cylinder(f, r) => {
                            (Surface::Cylinder { f: at(f), r: *r }, [turn, 1.0])
                        }
                        iges::Surface::Cone(f, r, angle) => {
                            let slope = libm::tan(*angle);
                            let slant = 1.0 / libm::cos(*angle);
                            (
                                Surface::Cone {
                                    f: at(f),
                                    r: *r,
                                    slope,
                                },
                                [turn, slant],
                            )
                        }
                        iges::Surface::Sphere(f, r) => {
                            (Surface::Sphere { f: at(f), r: *r }, [turn; 2])
                        }
                        iges::Surface::Torus(f, major, minor) => {
                            let (major, minor) = (*major, *minor);
                            (
                                Surface::Torus {
                                    f: at(f),
                                    major,
                                    minor,
                                },
                                [turn; 2],
                            )
                        }
                        iges::Surface::Patch {
                            degree,
                            knots,
                            controls,
                            weights,
                        } => {
                            assert!(face.outward, "{name}, {kind}");
                            let patch = Patch {
                                degree: *degree,
                                knots: knots.clone(),
                                controls: controls.clone(),
                                weights: weights.clone(),
                                samples: Default::default(),
                            };
                            (Surface::Patch(patch), [1.0; 2])
                        }
                    };
                    if face.loops.is_empty() {
                        wrong.push(format!("{name}, {kind}: a face without an edge"));
                    }
                    // Each path starts where the one before it ends, on the same turn of
                    // a spline surface.
                    for row in face.loops.iter().filter(|_| name.starts_with("a pin")) {
                        let end = |used: &iges::Use, last: bool| {
                            let controls = &used.path.as_ref().expect("a path").controls;
                            controls[if last == used.forward {
                                controls.len() - 1
                            } else {
                                0
                            }]
                        };
                        for (k, used) in row.iter().enumerate() {
                            let (a, b) = (end(used, true), end(&row[(k + 1) % row.len()], false));
                            let apart = [0, 1].map(|i| {
                                let by = b[i] - a[i];
                                match surface {
                                    Surface::Patch(_) => by.abs(),
                                    _ => (by - (by / 360.0).round() * 360.0).abs(),
                                }
                            });
                            if apart[0].max(apart[1]) > 1e-5 {
                                wrong.push(format!("{name}, {kind}: {apart:?} open"));
                            }
                        }
                    }
                    for used in face.loops.iter().flatten() {
                        let edge = &body.edges[used.edge];
                        let path = used.path.as_ref().expect("a path");
                        let path = Spline::<2> {
                            degree: path.degree,
                            knots: path.knots.clone(),
                            controls: path.controls.clone(),
                            weights: None,
                            kept: Default::default(),
                        };
                        // A path of thousands of pieces is close too, and OpenCASCADE
                        // loses the face.
                        let pieces = path.controls.len() / path.degree;
                        if name.starts_with("a pin") && pieces > 100 {
                            wrong.push(format!("{name}, {kind}: a path in {pieces} pieces"));
                        }
                        for k in 0..=16 {
                            let t = edge.range[0]
                                + (edge.range[1] - edge.range[0]) * f64::from(k) / 16.0;
                            let on = match &edge.curve {
                                iges::Curve::Spline {
                                    degree,
                                    knots,
                                    controls,
                                    weights,
                                } => {
                                    let curve = Spline::<3> {
                                        degree: *degree,
                                        knots: knots.clone(),
                                        controls: controls.clone(),
                                        weights: weights.clone(),
                                        kept: Default::default(),
                                    };
                                    curve.at(t).0
                                }
                                iges::Curve::Circle { frame: f, radius } => {
                                    let (s, c) = libm::sincos(t);
                                    along(along(f.origin, f.x, radius * c), f.y, radius * s)
                                }
                                iges::Curve::Line([a, b]) => {
                                    along(*a, sub(*b, *a), f64::from(k) / 16.0)
                                }
                            };
                            let mut at = path.at(t).0;
                            if matches!(surface, Surface::Torus { .. }) {
                                at = [360.0 - at[1], at[0]];
                            }
                            let [u, v] = at;
                            let off = dist(surface.point([u / unit[0], v / unit[1]]), on);
                            checked += 1;
                            // Two paths meet at a corner, each a gap from it at most.
                            if off > 2.0 * gap + 1e-5 {
                                wrong.push(format!("{name}, {kind}: {off:.1e} mm off at {t}"));
                            }
                        }
                    }
                }
            }
        }
        assert!(checked > 200, "{checked}");
        assert!(wrong.is_empty(), "{wrong:#?}");
    }
}
