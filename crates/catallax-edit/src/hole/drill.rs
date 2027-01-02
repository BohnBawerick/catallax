//! A drill's shape as a solid: bands of cylinders and cones about one axis.

use std::sync::Arc;

use catallax_recipe::Origin;

use crate::geom::{Curve, Frame, Surface, along, dist, sub, unit};
use crate::solid::{Edge, Face, Solid, Use, Vertex};

/// One band of a drill, in the drilling direction.
#[derive(Clone, Debug)]
pub struct DrillBand {
    /// Depths along the axis from the placement point, increasing.
    pub depth: [f64; 2],
    /// Radii at the two depths. Only the last may end at zero.
    pub radius: [f64; 2],
    /// Origins of the band's wall.
    pub wall: Vec<Origin>,
    /// Origins of the flat at the band's end, where it has one.
    pub end: Vec<Origin>,
}

/// The solid of a drill with these bands, from a point along a direction. `None` where the bands have no length.
pub fn solid(o: [f64; 3], z: [f64; 3], bands: &[DrillBand]) -> Option<Solid> {
    let f = Frame::new(o, z, None)?;
    let mut out = Solid::default();
    let mut rings: Vec<([f64; 2], usize)> = Vec::new();
    let mut ring = |out: &mut Solid, h: f64, r: f64| -> usize {
        if let Some((_, edge)) = rings
            .iter()
            .find(|(at, _)| (at[0] - h).abs() < 1e-9 && (at[1] - r).abs() < 1e-9)
        {
            return *edge;
        }
        let at = Frame {
            o: along(f.o, f.z, h),
            ..f
        };
        out.vertices_mut().push(Vertex {
            p: along(at.o, f.x, r),
            tol: 0.0,
        });
        let v = out.vertices().len() - 1;
        out.edges_mut().push(Edge {
            curve: Arc::new(Curve::circle(at, r)),
            range: [0.0, std::f64::consts::TAU],
            ends: [v, v],
            tol: 0.0,
        });
        rings.push(([h, r], out.edges().len() - 1));
        out.edges().len() - 1
    };
    let one = |edge: usize, forward: bool| Use { edge, forward };
    let flat = |h: f64, same: bool, loops: Vec<Vec<Use>>, origins: Vec<Origin>| Face {
        surface: Arc::new(Surface::Plane(Frame {
            o: along(f.o, f.z, h),
            ..f
        })),
        same,
        loops,
        points: Vec::new(),
        origins,
        tol: 0.0,
        moved: 0.0,
        body: 0,
    };
    let first = bands.first()?;
    let low = ring(&mut out, first.depth[0], first.radius[0]);
    out.faces_mut().push(flat(
        first.depth[0],
        false,
        vec![vec![one(low, false)]],
        first.wall.clone(),
    ));
    for (i, band) in bands.iter().enumerate() {
        let [h, k] = band.depth;
        let [r, s] = band.radius;
        let low = ring(&mut out, h, r);
        let slope = (s - r) / (k - h);
        let surface = if slope.abs() < 1e-12 {
            Surface::Cylinder { f, r }
        } else {
            Surface::Cone {
                f: Frame {
                    o: along(f.o, f.z, h),
                    ..f
                },
                r,
                slope,
            }
        };
        let mut face = Face {
            surface: Arc::new(surface),
            same: true,
            loops: Vec::new(),
            points: Vec::new(),
            origins: band.wall.clone(),
            tol: 0.0,
            moved: 0.0,
            body: 0,
        };
        if s < 1e-9 {
            out.vertices_mut().push(Vertex {
                p: along(f.o, f.z, k),
                tol: 0.0,
            });
            face.loops.push(vec![one(low, true)]);
            face.points.push(out.vertices().len() - 1);
            out.faces_mut().push(face);
            return Some(out);
        }
        let high = ring(&mut out, k, s);
        let ends = [out.edges()[low].ends[0], out.edges()[high].ends[0]];
        let (p, q) = (out.vertices()[ends[0]].p, out.vertices()[ends[1]].p);
        out.edges_mut().push(Edge {
            curve: Arc::new(Curve::Line {
                o: p,
                d: unit(sub(q, p))?,
            }),
            range: [0.0, dist(p, q)],
            ends,
            tol: 0.0,
        });
        let seam = out.edges().len() - 1;
        face.loops.push(vec![
            one(low, true),
            one(seam, true),
            one(high, false),
            one(seam, false),
        ]);
        out.faces_mut().push(face);
        let end = if band.end.is_empty() {
            band.wall.clone()
        } else {
            band.end.clone()
        };
        match bands.get(i + 1) {
            None => out
                .faces_mut()
                .push(flat(k, true, vec![vec![one(high, true)]], end)),
            Some(next) if (next.radius[0] - s).abs() > 1e-9 => {
                let other = ring(&mut out, k, next.radius[0]);
                let narrows = next.radius[0] < s;
                out.faces_mut().push(flat(
                    k,
                    narrows,
                    vec![vec![one(high, true)], vec![one(other, false)]],
                    end,
                ));
            }
            Some(_) => {}
        }
    }
    Some(out)
}
