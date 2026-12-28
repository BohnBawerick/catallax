//! SCRATCH REVIEW PROBE: fills the one solid from today's reader and runs its checks.
use std::collections::BTreeMap;
use std::sync::Arc;

use catallax_numbers::{Decider, Rational, Real};
use catallax_shapes as s;
use catallax_shapes::binary64::SurfaceForm;
use catallax_topology::{
    self as topo, Coedge, Edge, Face, Loop, Lump, Model, Sense, Shell, Tolerance, Trace, TracePath,
    Vertex,
};

use super::geom::{Curve, Surface, V, cross, dot, norm, sub};
use super::solid::Solid;
use super::*;

fn q(x: f64) -> Rational {
    Rational::from_f64_exact(x).unwrap_or_else(Rational::zero)
}
fn r(x: f64) -> Real {
    Real::from_rational(q(x))
}
fn pt(p: V) -> s::Point3 {
    s::Point3 { x: r(p[0]), y: r(p[1]), z: r(p[2]) }
}
fn vc(p: V) -> s::Vector3 {
    s::Vector3 { x: r(p[0]), y: r(p[1]), z: r(p[2]) }
}

fn spline3(sp: &super::geom::Spline<3>, dec: &mut Decider) -> Result<s::BSplineCurve, String> {
    let weights = match &sp.weights {
        Some(w) => w.iter().map(|w| r(*w)).collect(),
        None => sp.controls.iter().map(|_| r(1.0)).collect(),
    };
    s::BSplineCurve::new(
        sp.degree,
        sp.knots.iter().map(|k| q(*k)).collect(),
        sp.controls.iter().map(|c| pt(*c)).collect(),
        weights,
        dec,
    )
    .map_err(|e| format!("curve spline: {} {}", e.code, e.detail))
}

fn curve(c: &Curve, dec: &mut Decider) -> Result<s::Curve, String> {
    Ok(match c {
        Curve::Line { o, d } => s::Curve::Line(s::Line { origin: pt(*o), dir: vc(*d) }),
        Curve::Ellipse { f, a, b } if a == b => s::Curve::Circle(s::Circle {
            center: pt(f.o),
            normal: vc(f.z),
            radius_sq: Real::from_rational(&q(*a) * &q(*a)),
            ref_dir: vc(f.x),
        }),
        Curve::Ellipse { f, a, b } => s::Curve::Ellipse(s::Ellipse {
            center: pt(f.o),
            normal: vc(f.z),
            major_dir: vc(f.x),
            major_sq: Real::from_rational(&q(*a) * &q(*a)),
            minor_sq: Real::from_rational(&q(*b) * &q(*b)),
        }),
        Curve::Hyperbola { f, a, b } => s::Curve::Charted(s::ChartedCurve::Hyperbola(s::Hyperbola {
            center: pt(f.o),
            normal: vc(f.z),
            major_dir: vc(f.x),
            major_sq: Real::from_rational(&q(*a) * &q(*a)),
            minor_sq: Real::from_rational(&q(*b) * &q(*b)),
        })),
        Curve::Parabola { f, focal } => s::Curve::Charted(s::ChartedCurve::Parabola(s::Parabola {
            vertex: pt(f.o),
            normal: vc(f.z),
            axis_dir: vc(f.x),
            focal: r(*focal),
        })),
        Curve::Spline(sp) => s::Curve::BSpline(spline3(sp, dec)?),
    })
}

fn surface(sf: &Surface, sample: &[V], dec: &mut Decider) -> Result<s::Surface, String> {
    Ok(match sf {
        Surface::Plane(f) => s::Surface::Plane(s::Plane { origin: pt(f.o), normal: vc(f.z), ref_dir: vc(f.x) }),
        Surface::Cylinder { f, r: rad } => s::Surface::Cylinder(s::Cylinder {
            origin: pt(f.o),
            axis: vc(f.z),
            radius_sq: Real::from_rational(&q(*rad) * &q(*rad)),
            ref_dir: vc(f.x),
        }),
        Surface::Cone { f, r: rad, slope } => {
            let z = -rad / slope;
            let apex: V = std::array::from_fn(|i| f.o[i] + f.z[i] * z);
            let (axis, slope) = if *slope < 0.0 {
                (f.z.map(|x| -x), -slope)
            } else {
                (f.z, *slope)
            };
            s::Surface::Cone(s::Cone { apex: pt(apex), axis: vc(axis), slope: r(slope), ref_dir: vc(f.x) })
        }
        Surface::Sphere { f, r: rad } => s::Surface::Sphere(s::Sphere {
            center: pt(f.o),
            radius: r(*rad),
            axis: vc(f.z),
            ref_dir: vc(f.x),
        }),
        Surface::Torus { f, major, minor } => {
            if minor < major {
                s::Surface::Torus(s::Torus { center: pt(f.o), axis: vc(f.z), major: r(*major), minor: r(*minor), ref_dir: vc(f.x) })
            } else {
                // The inner part lies where the tube angle is past the axis.
                let inner = sample.iter().filter(|p| {
                    let l = f.local(**p);
                    let rho = l[0].hypot(l[1]);
                    let at = |rho: f64| (((rho - major).powi(2) + l[2] * l[2]).sqrt() - minor).abs();
                    at(-rho) < at(rho)
                }).count();
                if inner * 2 > sample.len() {
                    s::Surface::Charted(s::ChartedSurface::TorusInside(s::TorusInside {
                        center: pt(f.o), axis: vc(f.z), major: r(*major), minor: r(*minor), ref_dir: vc(f.x),
                    }))
                } else {
                    s::Surface::TorusSheet(s::TorusSheet { center: pt(f.o), axis: vc(f.z), major: r(*major), minor: r(*minor), ref_dir: vc(f.x) })
                }
            }
        }
        Surface::Patch(p) => {
            let count = [p.controls.len(), p.controls[0].len()];
            let controls = p.controls.iter().flatten().map(|c| pt(*c)).collect();
            let weights = match &p.weights {
                Some(w) => w.iter().flatten().map(|w| r(*w)).collect(),
                None => (0..count[0] * count[1]).map(|_| r(1.0)).collect(),
            };
            let knots = [0, 1].map(|i| p.knots[i].iter().map(|k| q(*k)).collect::<Vec<_>>());
            s::Surface::Charted(s::ChartedSurface::Spline(Arc::new(
                s::BSplineSurface::new(p.degree, knots, count, controls, weights, dec)
                    .map_err(|e| format!("surface spline: {} {}", e.code, e.detail))?,
            )))
        }
        Surface::Revolution { curve: c, f, .. } => s::Surface::Charted(s::ChartedSurface::Revolved(
            s::RevolvedSurface::new(curve(c, dec)?, pt(f.o), vc(f.z), dec)
                .map_err(|e| format!("revolved: {} {}", e.code, e.detail))?,
        )),
    })
}

fn kind(sf: &Surface) -> &'static str {
    match sf {
        Surface::Plane(_) => "plane",
        Surface::Cylinder { .. } => "cylinder",
        Surface::Cone { .. } => "cone",
        Surface::Sphere { .. } => "sphere",
        Surface::Torus { .. } => "torus",
        Surface::Patch(_) => "patch",
        Surface::Revolution { .. } => "revolution",
    }
}

struct Built {
    model: Model,
    body: topo::BodyId,
    largest_gap: f64,
    largest_tol: f64,
    raised: usize,
    missing_foot: usize,
    kinds: BTreeMap<&'static str, usize>,
}

/// `samples` steps in each smooth piece of a trace.
fn build(solid: &Solid, faces: &[usize], shells: &[Vec<usize>], samples: u32, dec: &mut Decider) -> Result<Built, String> {
    let mut m = Model::new();
    let tol = |x: f64| x.max(1e-7);
    let mut curves = BTreeMap::new();
    let mut edge_tol: BTreeMap<usize, f64> = BTreeMap::new();
    let mut vertex_tol: BTreeMap<usize, f64> = BTreeMap::new();
    let mut raised = 0;
    let mut kinds = BTreeMap::new();
    for &f in faces {
        for u in solid.faces[f].loops.iter().flatten() {
            let e = &solid.edges[u.edge];
            edge_tol.insert(u.edge, tol(e.tol));
        }
        for v in &solid.faces[f].points {
            vertex_tol.insert(*v, tol(solid.vertices[*v].tol));
        }
    }
    for (&i, &t) in &edge_tol {
        for v in solid.edges[i].ends {
            let own = tol(solid.vertices[v].tol);
            if own < t {
                raised += 1;
            }
            let held = vertex_tol.entry(v).or_insert(own);
            *held = held.max(t).max(own);
        }
    }
    let mut vertices = BTreeMap::new();
    let mut largest_tol: f64 = 0.0;
    for (&v, &t) in &vertex_tol {
        largest_tol = largest_tol.max(t);
        let p = solid.vertices[v].p;
        let point = m.geom_mut().add_point(s::PointDef::Explicit(pt(p)));
        vertices.insert(v, m.add_vertex(Vertex { point, tolerance: Some(Tolerance::new(q(t)).unwrap()) }));
    }
    let mut edges = BTreeMap::new();
    for (&i, &t) in &edge_tol {
        let e = &solid.edges[i];
        let id = m.geom_mut().add_curve(curve(&e.curve, dec)?);
        curves.insert(i, id);
        let [a, b] = e.ends;
        let edge = m.add_ranged_edge(
            Edge {
                curve: id,
                sense: Sense::Same,
                start: Some(vertices[&a]),
                end: Some(vertices[&b]),
                tolerance: Some(Tolerance::new(q(t)).unwrap()),
            },
            [q(e.range[0]), q(e.range[1])],
        );
        edges.insert(i, edge);
    }
    let mut made = BTreeMap::new();
    let mut largest_gap: f64 = 0.0;
    let mut missing_foot = 0;
    for &fi in faces {
        let face = &solid.faces[fi];
        *kinds.entry(kind(&face.surface)).or_insert(0) += 1;
        let mut sample: Vec<V> = Vec::new();
        for u in face.loops.iter().flatten() {
            let e = &solid.edges[u.edge];
            for k in 0..5 {
                sample.push(e.curve.point(e.range[0] + (e.range[1] - e.range[0]) * (f64::from(k) + 0.5) / 5.0));
            }
        }
        let sid = m.geom_mut().add_surface(surface(&face.surface, &sample, dec)?);
        let form: SurfaceForm = m.geom().surface_form(sid, dec).map_err(|e| e.detail.to_string())?.clone();
        // Which way the model's normal runs beside the reader's own.
        let at = match sample.first() {
            Some(p) => *p,
            None => solid.vertices[face.points.first().copied().unwrap_or(0)].p,
        };
        let limits = form.limits();
        let periods = form.periods();
        let region: [[f64; 2]; 2] = std::array::from_fn(|i| {
            limits[i]
                .filter(|l| l[0].is_finite() && l[1].is_finite())
                .or(periods[i].map(|p| [0.0, p]))
                .unwrap_or([-1e6, 1e6])
        });
        let mut vote = 0.0;
        for p in sample.iter().step_by(3).take(12) {
            let own = face.surface.foot(*p, None);
            if let Some(n) = form.nearest(region, own_point(&own, *p), None, || true)
                && let Some(mine) = form.normal(n.at.uv)
            {
                vote += dot(mine, own.normal);
            }
        }
        let _ = at;
        let same = (vote >= 0.0) == face.same;
        let mut loops = Vec::new();
        for row in &face.loops {
            let mut coedges = Vec::new();
            for u in row {
                let e = &solid.edges[u.edge];
                let coedge = Coedge { edge: edges[&u.edge], sense: if u.forward { Sense::Same } else { Sense::Reversed } };
                if matches!(*face.surface, Surface::Plane(_)) {
                    coedges.push(m.add_coedge(coedge));
                    continue;
                }
                let cform = m.geom().curve_form(curves[&u.edge], dec).map_err(|e| e.detail.to_string())?.ok_or("no curve form")?.clone();
                let mut breaks = cform.breaks(e.range);
                breaks.retain(|t| (e.range[0]..=e.range[1]).contains(t));
                breaks.sort_by(f64::total_cmp);
                breaks.dedup();
                let mut ts = Vec::new();
                for part in breaks.windows(2) {
                    for k in 0..samples {
                        ts.push(part[0] + (part[1] - part[0]) * f64::from(k) / f64::from(samples));
                    }
                }
                ts.push(e.range[1]);
                ts.dedup_by(|a, b| (*a - *b).abs() <= 1e-9 * (e.range[1] - e.range[0]));
                let mut uvs: Vec<Option<[f64; 2]>> = vec![None; ts.len()];
                let middle = ts.len() / 2;
                let order: Vec<usize> = (middle..ts.len()).chain((0..middle).rev()).collect();
                for &k in &order {
                    let near = if k > middle { uvs[k - 1] } else if k < middle { uvs[k + 1] } else { None };
                    let p = cform.point(ts[k]);
                    let found = form.nearest(region, p, near, || true);
                    let Some(found) = found else {
                        missing_foot += 1;
                        uvs[k] = near;
                        continue;
                    };
                    let mut uv = found.at.uv;
                    largest_gap = largest_gap.max(found.at.gap);
                    if let Some(near) = near {
                        for i in 0..2 {
                            if let Some(period) = periods[i] {
                                uv[i] += ((near[i] - uv[i]) / period).round() * period;
                            }
                        }
                        // At a pole or an apex one parameter says nothing.
                        for i in 0..2 {
                            let mut moved = uv;
                            moved[i] += 0.1;
                            if norm(sub(form.point(moved), form.point(uv))) < 1e-9 {
                                uv[i] = near[i];
                            }
                        }
                    }
                    uvs[k] = Some(uv);
                }
                let mut knots = vec![q(ts[0])];
                knots.extend(ts.iter().map(|t| q(*t)));
                knots.push(q(*ts.last().unwrap()));
                let controls = uvs.iter().map(|uv| { let uv = uv.unwrap_or([0.0; 2]); pt([uv[0], uv[1], 0.0]) }).collect();
                let weights = ts.iter().map(|_| r(1.0)).collect();
                let path = s::BSplineCurve::new(1, knots, controls, weights, dec)
                    .map_err(|e| format!("trace: {} {}", e.code, e.detail))?;
                coedges.push(m.add_traced_coedge(coedge, Trace::new(TracePath::Curve(path))));
            }
            loops.push(m.add_loop(Loop::Coedges(coedges)));
        }
        for v in &face.points {
            loops.push(m.add_loop(Loop::Vertex(vertices[v])));
        }
        let ftol = (face.tol > 0.0).then(|| Tolerance::new(q(face.tol)).unwrap());
        made.insert(fi, m.add_face(Face { surface: sid, sense: if same { Sense::Same } else { Sense::Reversed }, loops, tolerance: ftol }));
    }
    let shells: Vec<_> = shells
        .iter()
        .map(|own| m.add_shell(Shell { faces: own.iter().map(|f| made[f]).collect() }))
        .collect();
    let lump = m.add_lump(Lump { shells });
    let body = m.add_body(topo::Body { kind: topo::BodyKind::Solid, lumps: vec![lump], wires: Vec::new(), marks: Default::default() });
    Ok(Built { model: m, body, largest_gap, largest_tol, raised, missing_foot, kinds })
}

fn own_point(_own: &super::geom::Foot, p: V) -> V {
    p
}

/// The faces of one file body as shells, the outer one first: that with the widest box.
fn shells_of(solid: &Solid, faces: &[usize]) -> Vec<Vec<usize>> {
    let mut parent: Vec<usize> = (0..solid.faces.len()).collect();
    fn find(p: &mut [usize], mut i: usize) -> usize {
        while p[i] != i {
            p[i] = p[p[i]];
            i = p[i];
        }
        i
    }
    let mut users: BTreeMap<usize, usize> = BTreeMap::new();
    let mut corners: BTreeMap<usize, usize> = BTreeMap::new();
    for &f in faces {
        for u in solid.faces[f].loops.iter().flatten() {
            let other = *users.entry(u.edge).or_insert(f);
            let (a, b) = (find(&mut parent, f), find(&mut parent, other));
            parent[a] = b;
        }
        for v in &solid.faces[f].points {
            let other = *corners.entry(*v).or_insert(f);
            let (a, b) = (find(&mut parent, f), find(&mut parent, other));
            parent[a] = b;
        }
    }
    let mut groups: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for &f in faces {
        let root = find(&mut parent, f);
        groups.entry(root).or_default().push(f);
    }
    let width = |own: &Vec<usize>| {
        let mut low = [f64::INFINITY; 3];
        let mut high = [f64::NEG_INFINITY; 3];
        for &f in own {
            for u in solid.faces[f].loops.iter().flatten() {
                let e = &solid.edges[u.edge];
                for k in 0..=8 {
                    let p = e.curve.point(e.range[0] + (e.range[1] - e.range[0]) * f64::from(k) / 8.0);
                    for i in 0..3 {
                        low[i] = low[i].min(p[i]);
                        high[i] = high[i].max(p[i]);
                    }
                }
            }
        }
        (0..3).map(|i| (high[i] - low[i]).max(0.0)).sum::<f64>()
    };
    let mut out: Vec<Vec<usize>> = groups.into_values().collect();
    out.sort_by(|a, b| width(b).total_cmp(&width(a)));
    let _ = cross([0.0; 3], [0.0; 3]);
    out
}

impl EditSolid {
    /// SCRATCH: one line of JSON for each body of the file.
    pub fn review_probe(opened: &OpenedStep, samples: u32, dec: &mut Decider) -> Vec<String> {
        let mut out = Vec::new();
        let origin = |_: &str| Vec::new();
        for (index, source) in opened.source().bodies().iter().enumerate() {
            let name = source.name().to_string();
            let tier = opened.bodies()[index].tier();
            let solid = match opened_body(opened, index, &origin, dec) {
                Ok(s) => s,
                Err(e) => {
                    out.push(format!("{{\"body\":{index},\"stage\":\"read\",\"error\":{:?}}}", format!("{} {}", e.code, e.detail)));
                    continue;
                }
            };
            let faces: Vec<usize> = (0..solid.faces.len()).collect();
            let shells = shells_of(&solid, &faces);
            // A body of the file that holds separate solids is one lump each
            // in the real model; here each connected part is measured on its own.
            let built = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| build(&solid, &faces, &shells, samples, &mut Decider::default())));
            let mut b = match built {
                Ok(Ok(b)) => b,
                Ok(Err(e)) => {
                    out.push(format!("{{\"body\":{index},\"stage\":\"build\",\"error\":{:?}}}", e));
                    continue;
                }
                Err(_) => {
                    out.push(format!("{{\"body\":{index},\"stage\":\"build\",\"error\":\"panic\"}}"));
                    continue;
                }
            };
            let structure: Vec<String> = b.model.check(b.body).iter().map(|f| format!("{}: {}", f.code, f.detail)).collect();
            let started = std::time::Instant::now();
            let measures = b.model.shell_measures(b.body, &mut Decider::default());
            let measures = match measures {
                Ok(m) => m.iter().map(|m| m.map(|m| [m.volume, m.area])).collect::<Vec<_>>(),
                Err(e) => {
                    out.push(format!("{{\"body\":{index},\"stage\":\"measure\",\"error\":{:?}}}", e.detail.to_string()));
                    continue;
                }
            };
            let mut check_dec = Decider::default();
            let faults = match b.model.check_tolerances(b.body, &mut check_dec) {
                Ok(f) => f.iter().map(|f| format!("{}: {}", f.code, f.detail)).collect::<Vec<_>>(),
                Err(e) => vec![format!("REFUSED {} {}", e.code, e.detail)],
            };
            let ms = started.elapsed().as_millis();
            // Is a reported contact there? Dense places along the edge, their
            // feet on the face, and the reader's own test of what is in it.
            let used: std::collections::BTreeSet<usize> = faces.iter().flat_map(|f| solid.faces[*f].loops.iter().flatten().map(|u| u.edge)).collect();
            let used: Vec<usize> = used.into_iter().collect();
            if let Ok(read) = super::solid::Read::new(&solid, &mut Decider::default()) {
                let number = |text: &str, word: &str| -> Option<usize> {
                    let at = text.find(&format!("{word} #"))? + word.len() + 2;
                    text[at..].chars().take_while(char::is_ascii_digit).collect::<String>().parse().ok()
                };
                for fault in faults.iter().filter(|f| f.starts_with("topology.zones-touch")).take(8) {
                    let head = fault.split(" share no").next().unwrap_or("");
                    let (Some(f), Some(e)) = (number(head, "face"), number(head, "edge")) else { continue };
                    let face = &solid.faces[faces[f]];
                    let edge = &solid.edges[used[e]];
                    let mut inside = (f64::INFINITY, 0.0);
                    let mut anywhere = f64::INFINITY;
                    for k in 0..=4000 {
                        let t = edge.range[0] + (edge.range[1] - edge.range[0]) * f64::from(k) / 4000.0;
                        let p = edge.curve.point(t);
                        let foot = face.surface.foot(p, None);
                        anywhere = anywhere.min(foot.signed.abs());
                        let on: V = std::array::from_fn(|i| p[i] - foot.normal[i] * foot.signed);
                        if foot.signed.abs() < inside.0 && read.place(faces[f], on, 0.0) != super::solid::Place::Out {
                            inside = (foot.signed.abs(), f64::from(k) / 4000.0);
                        }
                    }
                    out.push(format!(
                        "{{\"body\":{index},\"stage\":\"contact\",\"face\":{f},\"edge\":{e},\"surface\":\"{}\",\"loops\":{},\"nearest_in_face_mm\":\"{:e}\",\"at\":{},\"nearest_to_surface_mm\":\"{:e}\"}}",
                        kind(&face.surface), face.loops.len(), inside.0, inside.1, anywhere
                    ));
                }
            }
            let passed = !b.model.passed_checks(b.body).is_empty();
            let measures: Vec<String> = measures.iter().map(|m| m.map_or("null".to_string(), |[v, a]| format!("[{v},{a}]"))).collect();
            out.push(format!(
                "{{\"body\":{index},\"name\":{:?},\"tier\":{:?},\"faces\":{},\"kinds\":{:?},\"shells\":[{}],\"gap\":{},\"tol\":{},\"raised\":{},\"nofoot\":{},\"passed\":{},\"ms\":{ms},\"structure\":{:?},\"faults\":{:?}}}",
                name,
                format!("{tier:?}"),
                faces.len(),
                format!("{:?}", b.kinds),
                measures.join(","),
                b.largest_gap,
                b.largest_tol,
                b.raised,
                b.missing_foot,
                passed,
                structure.iter().take(6).collect::<Vec<_>>(),
                faults.iter().take(6).collect::<Vec<_>>(),
            ));
        }
        out
    }
}
