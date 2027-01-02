//! Flat faces of a body made into a new solid of constant thickness (RECIPE.md section
//! 4.12): the face, the same face moved along its normal, and a wall swept from each edge of
//! its boundary. Such a solid never runs into itself.

use std::collections::BTreeMap;
use std::sync::Arc;

use catallax_numbers::{Decider, Refusal};
use catallax_recipe::{EdgeName, FaceRef, Origin, Role, StepId};

use crate::geom::{Bounds, Curve, Frame, Map, Surface, add, along, cross, dot, mul};
use crate::solid::{Edge, Face, Read, Solid, Use, Vertex, refuse};
use crate::{hollow::level, swept};

fn flat(why: &str) -> Refusal {
    refuse("tolerant.thicken", why)
}

/// The solid of thickness `t` on the chosen faces, along their outward normals where
/// `front`, and into the body otherwise.
pub fn thicken(
    source: &Solid,
    faces: &[FaceRef],
    t: f64,
    front: bool,
    step: &StepId,
    dec: &mut Decider,
) -> Result<Solid, Refusal> {
    if t.is_nan() || t <= 0.0 {
        return Err(flat("a thickness is more than nothing"));
    }
    let read = Read::new(source, dec)?;
    let chosen = level::chosen(&read, faces)?;
    let beside = |edge: usize, face: usize| {
        let users = read.users[edge].iter();
        users.map(|(f, _)| *f).find(|f| *f != face)
    };
    let mut out = Solid::default();
    for &i in &chosen {
        let face = &source.faces()[i];
        let Surface::Plane(plane) = &*face.surface else {
            return Err(flat(
                "Coming soon: only flat faces of such a part are thickened",
            ));
        };
        let uses = || face.loops.iter().flatten();
        if uses().any(|u| beside(u.edge, i).is_some_and(|f| chosen.contains(&f))) {
            return Err(flat(
                "Coming soon: faces that meet are thickened one at a time",
            ));
        }
        dec.charge_work(64 + 16 * uses().count() as u64)?;
        let n = if face.same {
            plane.z
        } else {
            mul(plane.z, -1.0)
        };
        // The two flat ends, the lower one first along the normal.
        let [low, high] = if front { [0.0, t] } else { [-t, 0.0] };
        let level = |h: f64| Map {
            rows: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
            shift: mul(n, h),
        };
        let mut corners: [BTreeMap<usize, usize>; 2] = Default::default();
        let mut rims: [BTreeMap<usize, usize>; 2] = Default::default();
        let mut posts: BTreeMap<usize, usize> = BTreeMap::new();
        let mut reach = Bounds::EMPTY;
        for u in uses() {
            let edge = &source.edges()[u.edge];
            for s in 0..=8 {
                let range = edge.range;
                let p = edge
                    .curve
                    .point(range[0] + (range[1] - range[0]) * f64::from(s) / 8.0);
                reach.take(add(p, mul(n, low)));
                reach.take(add(p, mul(n, high)));
            }
            for (k, h) in [low, high].into_iter().enumerate() {
                let ends = edge.ends.map(|v| {
                    *corners[k].entry(v).or_insert_with(|| {
                        let own = &source.vertices()[v];
                        out.vertices_mut().push(Vertex {
                            p: add(own.p, mul(n, h)),
                            tol: own.tol,
                        });
                        out.vertices().len() - 1
                    })
                });
                rims[k].entry(u.edge).or_insert_with(|| {
                    out.edges_mut().push(Edge {
                        curve: Arc::new(level(h).curve(&edge.curve)),
                        range: edge.range,
                        ends,
                        tol: edge.tol,
                    });
                    out.edges().len() - 1
                });
            }
        }
        // The flat ends. The lower one is seen from below.
        for (k, h) in [low, high].into_iter().enumerate() {
            let rows = face.loops.iter().map(|row| {
                let own = row.iter().map(|u| Use {
                    edge: rims[k][&u.edge],
                    forward: u.forward,
                });
                own.collect()
            });
            let mut end = Face {
                surface: Arc::new(Surface::Plane(Frame {
                    o: add(plane.o, mul(n, h)),
                    ..*plane
                })),
                same: face.same,
                loops: rows.collect(),
                points: Vec::new(),
                origins: if h == 0.0 {
                    face.origins.clone()
                } else {
                    let of = face.origins.first().cloned();
                    of.map(|of| Origin {
                        step: step.clone(),
                        role: Role::Offset { of: Box::new(of) },
                    })
                    .into_iter()
                    .collect()
                },
                tol: face.tol,
                moved: face.moved,
                body: 0,
            };
            if k == 0 {
                end.turn_over();
            }
            out.faces_mut().push(end);
        }
        // The walls.
        for u in uses() {
            let edge = &source.edges()[u.edge];
            let [bottom, top] = [0, 1].map(|k| Use {
                edge: rims[k][&u.edge],
                forward: u.forward,
            });
            let back = Use {
                forward: !top.forward,
                ..top
            };
            let loops = if edge.ends[0] == edge.ends[1] {
                vec![vec![bottom], vec![back]]
            } else {
                let mut post = |v: usize| {
                    *posts.entry(v).or_insert_with(|| {
                        let ends = [corners[0][&v], corners[1][&v]];
                        let o = out.vertices()[ends[0]].p;
                        out.edges_mut().push(Edge {
                            curve: Arc::new(Curve::Line { o, d: n }),
                            range: [0.0, t],
                            ends,
                            tol: source.vertices()[v].tol,
                        });
                        out.edges().len() - 1
                    })
                };
                let [from, to] = if u.forward {
                    edge.ends
                } else {
                    [edge.ends[1], edge.ends[0]]
                };
                let up = Use {
                    edge: post(to),
                    forward: true,
                };
                let down = Use {
                    edge: post(from),
                    forward: false,
                };
                vec![vec![bottom, up, back, down]]
            };
            let lower = &out.edges()[rims[0][&u.edge]];
            let run = lower.curve.clone();
            let surface = swept::along(&run, n, edge.range, &reach)
                .ok_or_else(|| flat("a wall could not be swept from an edge"))?;
            // Outward of a wall is to the right of the way round the face.
            let middle = edge.middle();
            let way = run
                .tangent(middle)
                .ok_or_else(|| flat("an edge has no direction"))?;
            let outward = cross(if u.forward { way } else { mul(way, -1.0) }, n);
            let p = along(run.point(middle), n, 0.5 * t);
            let same = dot(surface.foot(p, None).normal, outward) > 0.0;
            let name = (face.origins.first())
                .zip(beside(u.edge, i).and_then(|f| source.faces()[f].origins.first()))
                .and_then(|(a, b)| EdgeName::new(a.clone(), b.clone()).ok());
            out.faces_mut().push(Face {
                surface: Arc::new(surface),
                same,
                loops,
                points: Vec::new(),
                origins: name
                    .into_iter()
                    .map(|edge| Origin {
                        step: step.clone(),
                        role: Role::Rim { edge },
                    })
                    .collect(),
                tol: edge.tol,
                moved: 0.0,
                body: 0,
            });
        }
    }
    if out.faces().is_empty() {
        return Err(flat("no face was chosen"));
    }
    // Each chosen face makes a solid of its own.
    let mut first = 0;
    for (body, &i) in chosen.iter().enumerate() {
        let walls: usize = source.faces()[i].loops.iter().map(Vec::len).sum();
        for face in &mut out.faces_mut()[first..first + 2 + walls] {
            face.body = body;
        }
        first += 2 + walls;
    }
    out.name.clone_from(&source.name);
    out.check_closed()
        .map_err(|why| flat(&format!("the walls do not close: {why}")))?;
    out.measure(&|_| true, dec)?;
    Ok(out)
}
