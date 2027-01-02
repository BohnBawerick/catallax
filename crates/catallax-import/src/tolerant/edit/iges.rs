//! A binary64 solid as the shapes IGES has.

use std::sync::Arc;

use catallax_numbers::{Decider, Refusal};
use catallax_topology::Model;

use super::close::CLOSE;
use super::geom::{Curve, Frame, Patch, Spline, Surface, V, along, sub};
use super::model::{Added, Drawn, add};
use super::outline::reaches_tip;
use super::seam::seams;
use super::solid::{Read, Solid};
use super::write::{longer_or_own, paths, ready, surface_written};

/// Adds the solid to a model as a body that the IGES writer writes.
pub(super) fn body(model: &mut Model, solid: &Solid, dec: &mut Decider) -> Result<Added, Refusal> {
    let drawn = longer_or_own(solid, dec, drawn)?;
    add(model, &drawn, dec)
}

/// The solid with the boundaries and paths of its STEP file, on the surfaces IGES has.
fn drawn(solid: &Solid, dec: &mut Decider) -> Result<Drawn, Refusal> {
    let mut solid = solid.clone();
    for i in 0..solid.faces().len() {
        if let Surface::Revolution { curve, f, range } = surface_written(&solid, i) {
            let patch = Surface::Patch(turned(&curve.spline(range), &f));
            solid.faces_mut()[i].surface = Arc::new(patch);
        }
        // OpenCASCADE takes both copies of a seam for one where a spline surface closes
        // in its second parameter, or its face looks against it. So each is written
        // closing in its first, and looking out.
        let face = &mut solid.faces_mut()[i];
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
    for i in 0..solid.faces().len() {
        solid.faces_mut()[i].surface = Arc::new(surface_written(&solid, i));
    }
    // A path is over the parameters of its edge's curve as that is written.
    for e in solid.edges_mut() {
        let same = matches!(&*e.curve, Curve::Line { .. } | Curve::Spline(_));
        if !same && e.curve.radius().is_none() {
            e.curve = Arc::new(Curve::Spline(e.curve.spline(e.range)));
        }
    }
    // Shells or boundaries that touch at a corner have one each in the one solid.
    solid.part_rounds();
    let read = Read::new(&solid, dec)?;
    let mut found = Vec::with_capacity(solid.faces().len());
    for (i, face) in solid.faces().iter().enumerate() {
        let bare = matches!(*face.surface, Surface::Plane(_)) || reaches_tip(&solid, i);
        found.push(if bare {
            None
        } else {
            let rows = paths(&solid, &read, i, &face.surface, CLOSE, dec)?;
            let own = |row: Vec<(usize, _)>| row.into_iter().map(|(_, path)| path).collect();
            Some(rows.into_iter().map(own).collect())
        });
    }
    drop(read);
    Ok(Drawn {
        solid,
        paths: found,
        kept: false,
    })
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

/// A working curve as the spline an IGES file holds.
trait AsSplineOver {
    /// The curve over a range as a spline.
    fn spline(&self, range: [f64; 2]) -> Spline<3>;
}

impl AsSplineOver for Curve {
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
    use catallax_shapes::Surface as Shape;
    use catallax_topology::{BodyId, Coedge, Loop, Sense, TracePath};

    use super::*;
    use crate::tolerant::edit::drill::{DrillBand, solid};
    use crate::tolerant::edit::geom::{cross, dist, dot, unit};
    use crate::tolerant::edit::strip::Support;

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
        rod.vertices_mut()[0].p = along(rod.vertices()[0].p, [0.0, 0.0, 1.0], -0.003);
        assert_eq!(rod.tolerance(), 0.0);
        let mut model = Model::new();
        let body = body(&mut model, &rod, &mut Decider::default())
            .unwrap()
            .body;
        let gap = widest(&model, body);
        assert!((gap - 0.003).abs() < 1e-9, "{gap}");
    }

    /// A round window that touches the edge of its face: the two boundaries come together
    /// at one corner of the file, and each has its own in the one solid. The IGES file has
    /// one again.
    #[test]
    fn boundaries_that_touch_have_a_corner_each() {
        use crate::tolerant::edit::EditSolid;
        use crate::tolerant::opened::open_step;
        let step = catallax_recipe::StepId::new("part").unwrap();
        let dec = &mut Decider::default();
        for bytes in [
            &include_bytes!("../../../tests/fixtures/countersink-touching-its-edge.step")[..],
            include_bytes!("../../../tests/fixtures/reading/pocket-touching-top-rim.step"),
        ] {
            let sha256 = crate::sha256_hex(bytes);
            let opened = open_step(bytes, &sha256, &step, Default::default(), dec).unwrap();
            let whole = EditSolid::of_opened(&opened, &step, None, dec).unwrap();
            let mut model = Model::new();
            let added = body(&mut model, &whole.solid, dec).unwrap();
            let faults = model.check(added.body);
            assert!(faults.is_empty(), "{faults:?}");
            let corners = model.vertices_of_body(added.body);
            let places: std::collections::BTreeSet<String> = (corners.iter())
                .map(|v| format!("{:?}", model.geom().position(model.vertex(*v).point)))
                .collect();
            assert!(places.len() < corners.len());
            let options = catallax_iges::IgesOptions::default();
            let report =
                catallax_iges::write_iges(&model, &[added.body], &options, dec, &mut Vec::new());
            let report = report.unwrap();
            assert_eq!(report.vertices - report.added_vertices, places.len());
        }
    }

    /// The widest tolerance of a body.
    fn widest(model: &Model, body: BodyId) -> f64 {
        let corners = model.vertices_of_body(body).into_iter();
        let all = corners.filter_map(|v| model.vertex(v).tolerance.as_ref());
        all.map(|t| t.mm().to_f64_nearest()).fold(0.0, f64::max)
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
                let mut model = Model::new();
                let added = body(&mut model, &solid.solid, dec).unwrap();
                assert!(model.check(added.body).is_empty(), "{name}, {kind}");
                let gap = widest(&model, added.body);
                for face in added.faces {
                    let face = model.face(face).clone();
                    let surface = model.geom().surface(face.surface);
                    if matches!(surface, Shape::Plane(_)) {
                        continue;
                    }
                    let patch = matches!(surface, Shape::Charted(_));
                    assert!(!patch || face.sense == Sense::Same, "{name}, {kind}");
                    let surface = model
                        .geom()
                        .surface_form(face.surface, dec)
                        .unwrap()
                        .clone();
                    if face.loops.is_empty() {
                        wrong.push(format!("{name}, {kind}: a face without an edge"));
                    }
                    for row in &face.loops {
                        let Loop::Coedges(row) = model.loop_(*row) else {
                            continue;
                        };
                        let mut ends = Vec::new();
                        for used in row {
                            let Coedge { edge, sense } = *model.coedge(*used);
                            let range = model.edge_range(edge).expect("a range");
                            let range = [0, 1].map(|i| range[i].to_f64_nearest());
                            let path = model.trace(*used).expect("a path");
                            let curve = model.edge(edge).curve;
                            let curve = model.geom().curve_form(curve, dec).unwrap();
                            let curve = curve.expect("a curve with parameters").clone();
                            // A path of thousands of pieces is close too, and OpenCASCADE
                            // loses the face.
                            let pieces = match &path.path {
                                TracePath::Straight(_) => 1,
                                TracePath::Curve(path) => path.control_count() / path.degree(),
                            };
                            if name.starts_with("a pin") && pieces > 100 {
                                wrong.push(format!("{name}, {kind}: a path in {pieces} pieces"));
                            }
                            for k in 0..=16 {
                                let t = range[0] + (range[1] - range[0]) * f64::from(k) / 16.0;
                                let at = path.place(range, t, dec).unwrap();
                                let off = dist(surface.point(at), curve.point(t));
                                checked += 1;
                                // Two paths meet at a corner, each a gap from it at most.
                                if off > 2.0 * gap + 1e-5 {
                                    wrong.push(format!("{name}, {kind}: {off:.1e} mm off at {t}"));
                                }
                            }
                            let mut pair = range.map(|t| path.place(range, t, dec).unwrap());
                            if sense == Sense::Reversed {
                                pair.reverse();
                            }
                            ends.push(pair);
                        }
                        // Each path starts where the one before it ends, on the same turn of
                        // a spline surface.
                        for k in (0..ends.len()).filter(|_| name.starts_with("a pin")) {
                            let (a, b) = (ends[k][1], ends[(k + 1) % ends.len()][0]);
                            let apart = [0, 1].map(|i| {
                                let by = b[i] - a[i];
                                let turn = std::f64::consts::TAU;
                                if patch {
                                    by.abs()
                                } else {
                                    (by - (by / turn).round() * turn).abs()
                                }
                            });
                            if apart[0].max(apart[1]) > 1e-5 {
                                wrong.push(format!("{name}, {kind}: {apart:?} open"));
                            }
                        }
                    }
                }
            }
        }
        assert!(checked > 200, "{checked}");
        assert!(wrong.is_empty(), "{wrong:#?}");
    }

    /// An arc of the half plane of a turned face, at most half a turn.
    fn arc(centre: [f64; 2], r: f64, from: f64, to: f64) -> Spline<3> {
        let (from, to) = (from.to_radians(), to.to_radians());
        let (half, mid) = (0.5 * (to - from), 0.5 * (to + from));
        let at = |angle: f64, far: f64| {
            let (s, c) = libm::sincos(angle);
            [centre[0] + far * c, 0.0, centre[1] + far * s]
        };
        let w = libm::cos(half);
        Spline {
            degree: 2,
            knots: vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            controls: vec![at(from, r), at(mid, r / w), at(to, r)],
            weights: Some(vec![1.0, w, 1.0]),
            kept: Default::default(),
        }
    }

    /// A ring, a dome and a turned spline, each with borders that lean toward
    /// the axis. Carried on straight they pass through it and show their other
    /// side from there on. Up to the fold the foot is the one on the face
    /// carried on. Past it the foot is on the border, and never on the back.
    #[test]
    fn a_face_carried_on_ends_where_it_folds_over() {
        let knots = vec![0.0, 0.0, 0.0, 0.0, 1.0, 2.0, 2.0, 2.0, 2.0];
        let vase = [[6.0, 0.0], [7.5, 3.0], [5.0, 8.0], [2.5, 12.0], [2.0, 14.0]];
        let vase = Spline {
            degree: 3,
            knots,
            controls: vase.map(|[x, z]| [x, 0.0, z]).to_vec(),
            weights: None,
            kept: Default::default(),
        };
        let shapes = [
            ("ring", arc([9.0, 0.0], 4.0, -60.0, 100.0)),
            ("dome", arc([0.0, 0.0], 8.0, -40.0, 60.0)),
            ("vase", vase),
        ];
        let straight = Frame {
            o: [0.0; 3],
            x: [1.0, 0.0, 0.0],
            y: [0.0, 1.0, 0.0],
            z: [0.0, 0.0, 1.0],
        };
        let leaning = {
            let z = unit([0.3, 0.5, 0.8]).unwrap();
            let x = unit(cross([0.0, 1.0, 0.0], z)).unwrap();
            let y = cross(z, x);
            let o = [30.0, 30.0, 20.0];
            Frame { o, x, y, z }
        };
        const BY: f64 = 60.0;
        for (name, profile) in shapes {
            for f in [straight, leaning] {
                let placed = Spline {
                    controls: profile.controls.iter().map(|c| f.point(*c)).collect(),
                    ..profile.clone()
                };
                let own = turned(&placed, &f);
                let [from, to] = own.domain()[1];
                let wide = own.carried_on(BY);
                let [low, high] = wide.domain()[1];
                let on = Support {
                    face: 0,
                    own: Arc::new(Surface::Patch(own)),
                    surface: Arc::new(Surface::Patch(wide)),
                    same: true,
                };
                let mut folded = 0;
                for [border, far] in [[from, low], [to, high]] {
                    if border.total_cmp(&far).is_eq() {
                        continue;
                    }
                    let edge = f.local(on.own.point([0.0, border]));
                    let next = f.local(on.surface.point([0.0, border + 0.01 * (far - border)]));
                    // The way along the face to the axis, where it leans to it.
                    let lean = (edge[0] - next[0]) / dist(edge, next);
                    if lean < 0.05 {
                        continue;
                    }
                    let axis = edge[0] / lean;
                    for k in 0..40 {
                        let u = 6.2 * f64::from(k) / 40.0;
                        for share in [0.02, 0.2, 0.5, 0.8, 1.2, 1.7, 2.5] {
                            let v = border + (far - border) * share * axis / BY;
                            if (v - border).abs() > (far - border).abs() {
                                continue;
                            }
                            let q = on.surface.point([u, v]);
                            let n = on.surface.normal_at([u, v]).unwrap();
                            for reach in [-0.3, -0.1, 0.1, 0.3] {
                                let reach = reach * (1.0 - share).abs() * edge[0];
                                let p = along(q, n, reach);
                                let start = on.own.foot(p, None);
                                if !on.own.at_border(start.uv) {
                                    continue;
                                }
                                let raw = on.surface.foot_from(p, start.uv);
                                folded += usize::from(dot(raw.normal, start.normal) <= 0.0);
                                let (off, way) = on.off(p);
                                assert!(
                                    dot(way, start.normal) > 0.0,
                                    "{name}: the back of the face at {u}, {share} of the way, {reach} off"
                                );
                                assert!(off.abs() <= dist(p, on.own.point(start.uv)) + 1e-9);
                                if share < 1.0 {
                                    assert!(
                                        (off - reach).abs() < 1e-7,
                                        "{name}: {off} for {reach} at {u}, {share} of the way"
                                    );
                                }
                            }
                        }
                    }
                }
                assert!(folded > 0, "{name}: nothing here goes past the fold");
            }
        }
    }
}
