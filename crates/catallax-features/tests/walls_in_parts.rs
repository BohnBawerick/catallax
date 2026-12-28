//! Walls, and bodies grown and shrunk, where a moved face runs into itself or
//! into the face it goes on from, or comes past the axis it is turned about.
//!
//! Every part is drawn once as a profile in a plane. The solid is made from it
//! by a STEP file written here or by exact steps, and the result is held to the
//! definition by the profile alone: a point belongs to a wall where it is inside
//! and no farther from the profile than the thickness.
use catallax_import::tolerant::edit::EditSolid;
use catallax_import::tolerant::opened::open_step;
use catallax_numbers::Decider;
use catallax_recipe::{Recipe, StepId};
use serde_json::{Value, json};
use std::f64::consts::{PI, TAU};
use std::fmt::Write;

type P2 = [f64; 2];
type P3 = [f64; 3];

/// One side of a profile, from where the last one ends.
#[derive(Clone)]
enum Side {
    To(P2),
    /// A clamped cubic with even knots, by its controls after the first.
    Curve(Vec<P2>),
    /// An arc about a point, against the clock where it says so.
    Arc(P2, P2, bool),
}
use Side::{Arc, Curve, To};

/// A closed profile, its inside on the left. The first point is where the last
/// side ends.
struct Drawn(Vec<Side>);

fn end(side: &Side) -> P2 {
    match side {
        To(p) | Arc(_, p, _) => *p,
        Curve(row) => row[row.len() - 1],
    }
}

/// A point of a clamped cubic with even knots, by de Boor's steps.
fn cubic(controls: &[P2], s: f64) -> P2 {
    let spans = controls.len() - 3;
    let knot = |i: usize| (i.max(3) - 3).min(spans) as f64;
    let t = s * spans as f64;
    let k = 3 + (t.floor() as usize).min(spans - 1);
    let mut row: Vec<P2> = controls[k - 3..=k].to_vec();
    for r in 1..=3 {
        for j in (r..=3).rev() {
            let i = k - 3 + j;
            let a = (t - knot(i)) / (knot(i + 4 - r) - knot(i));
            row[j] = [0, 1].map(|c| (1.0 - a) * row[j - 1][c] + a * row[j][c]);
        }
    }
    row[3]
}

impl Drawn {
    fn sides(&self) -> impl Iterator<Item = (P2, &Side)> {
        let last = end(&self.0[self.0.len() - 1]);
        let starts = std::iter::once(last).chain(self.0.iter().map(end));
        starts.zip(&self.0)
    }

    /// The profile in short straight steps, without what runs along the axis of
    /// a turned one.
    fn steps(&self, turned: bool) -> Vec<[P2; 2]> {
        let mut out = Vec::new();
        for (from, side) in self.sides() {
            let points: Vec<P2> = match side {
                To(p) if turned && from[0] == 0.0 && p[0] == 0.0 => continue,
                To(p) => vec![from, *p],
                Curve(row) => {
                    let all: Vec<P2> = std::iter::once(from).chain(row.iter().copied()).collect();
                    (0..=600)
                        .map(|k| cubic(&all, f64::from(k) / 600.0))
                        .collect()
                }
                Arc(o, p, ccw) => {
                    let [a, b] = [from, *p].map(|q| (q[1] - o[1]).atan2(q[0] - o[0]));
                    let r = (from[0] - o[0]).hypot(from[1] - o[1]);
                    let turn = if *ccw {
                        (b - a).rem_euclid(TAU)
                    } else {
                        -(a - b).rem_euclid(TAU)
                    };
                    let at = |k: i32| a + turn * f64::from(k) / 200.0;
                    (0..=200)
                        .map(|k| [o[0] + r * at(k).cos(), o[1] + r * at(k).sin()])
                        .collect()
                }
            };
            out.extend(points.windows(2).map(|w| [w[0], w[1]]));
        }
        out
    }

    /// The part by exact steps, turned about the y axis.
    fn revolved(&self) -> EditSolid {
        let row = self.0.iter().enumerate().map(|(i, side)| {
            let text = |p: &P2| json!(p.map(|x| x.to_string()));
            match side {
                To(p) => json!({"kind": "line", "id": format!("s{i}"), "to": text(p)}),
                Arc(o, p, ccw) => json!({"kind": "arc", "id": format!("s{i}"), "centre": text(o),
                    "to": text(p), "turn": if *ccw { "ccw" } else { "cw" }}),
                Curve(_) => panic!("a spline is imported"),
            }
        });
        let row: Vec<Value> = row.collect();
        exact(&[
            json!({"id": "section", "op": "sketch", "plane": {"rotation": ["1", "0", "0", "0"],
                "translation": ["0", "0", "0"]}, "loops": [row]}),
            json!({"id": "part", "op": "revolve", "profile": "section", "angle": "360",
                "axis": {"point": ["0", "0", "0"], "direction": ["0", "1", "0"]}}),
        ])
    }

    /// The part by a STEP file, turned about the y axis or drawn out along z by
    /// a height, each side of the profile one face.
    fn imported(&self, height: Option<f64>) -> EditSolid {
        let mut file = File::default();
        let shell = match height {
            Some(height) => self.drawn_out(&mut file, height),
            None => self.turned(&mut file),
        };
        let bytes = file.close(&shell);
        let sha256 = catallax_import::sha256_hex(bytes.as_bytes());
        let step = StepId::new("part").unwrap();
        let dec = &mut Decider::default();
        let opened = open_step(bytes.as_bytes(), &sha256, &step, Default::default(), dec).unwrap();
        EditSolid::of_opened(&opened, &step, None, dec).unwrap()
    }

    fn drawn_out(&self, file: &mut File, height: f64) -> Vec<usize> {
        let sides: Vec<(P2, &Side)> = self.sides().collect();
        let at = |p: P2, z: f64| [p[0], p[1], z];
        let corners: Vec<[usize; 2]> = sides
            .iter()
            .map(|(p, _)| [0.0, height].map(|z| file.vertex(at(*p, z))))
            .collect();
        let count = sides.len();
        let mut rows = [Vec::new(), Vec::new()];
        let mut posts = Vec::new();
        for (i, (p, side)) in sides.iter().enumerate() {
            let next = (i + 1) % count;
            for k in 0..2 {
                let curve = file.curve(at(*p, height * k as f64), side);
                rows[k].push(file.edge(corners[i][k], corners[next][k], curve));
            }
            let up = file.line(at(*p, 0.0), [0.0, 0.0, 1.0]);
            posts.push(file.edge(corners[i][0], corners[i][1], up));
        }
        let mut faces = Vec::new();
        for (i, (p, side)) in sides.iter().enumerate() {
            let surface = if let To(q) = side {
                let d = [q[0] - p[0], q[1] - p[1]];
                file.plane(at(*p, 0.0), [d[1], -d[0], 0.0], [d[0], d[1], 0.0])
            } else {
                let curve = file.curve(at(*p, 0.0), side);
                let up = file.add("DIRECTION('',(0.,0.,1.))");
                let up = file.add(&format!("VECTOR('',#{up},1.)"));
                file.add(&format!("SURFACE_OF_LINEAR_EXTRUSION('',#{curve},#{up})"))
            };
            let next = (i + 1) % count;
            let row = [
                (rows[0][i], true),
                (posts[next], true),
                (rows[1][i], false),
                (posts[i], false),
            ];
            faces.push(file.face(surface, &[row.to_vec()]));
        }
        for k in 0..2 {
            let up = if k == 0 { -1.0 } else { 1.0 };
            let surface = file.plane(
                [0.0, 0.0, height * k as f64],
                [0.0, 0.0, up],
                [1.0, 0.0, 0.0],
            );
            let mut row: Vec<(usize, bool)> = rows[k].iter().map(|e| (*e, k == 1)).collect();
            if k == 0 {
                row.reverse();
            }
            faces.push(file.face(surface, &[row]));
        }
        faces
    }

    fn turned(&self, file: &mut File) -> Vec<usize> {
        let sides: Vec<(P2, &Side)> = self.sides().collect();
        // A circle at every corner off the axis.
        let rings: Vec<Option<(usize, usize)>> = sides
            .iter()
            .map(|(p, _)| {
                (p[0] > 0.0).then(|| {
                    let v = file.vertex([p[0], p[1], 0.0]);
                    let place = file.place([0.0, p[1], 0.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]);
                    let circle = file.add(&format!("CIRCLE('',#{place},{})", number(p[0])));
                    (v, file.edge(v, v, circle))
                })
            })
            .collect();
        let mut faces = Vec::new();
        for (i, (p, side)) in sides.iter().enumerate() {
            let ends = [rings[i], rings[(i + 1) % sides.len()]];
            let q = end(side);
            if ends == [None, None] {
                continue;
            }
            if let To(_) = side
                && (p[1] - q[1]).abs() < 1e-12
            {
                let surface =
                    file.plane([0.0, p[1], 0.0], [0.0, p[0] - q[0], 0.0], [1.0, 0.0, 0.0]);
                let rows = ends.iter().zip([true, false]);
                let rows: Vec<Vec<(usize, bool)>> = rows
                    .filter_map(|(ring, way)| Some(vec![((*ring)?.1, way)]))
                    .collect();
                faces.push(file.face(surface, &rows));
                continue;
            }
            let [(v, first), (w, last)] = ends.map(|ring| ring.expect("a side off the axis"));
            let start = [p[0], p[1], 0.0];
            let seam = file.curve(start, side);
            let seam = file.edge(v, w, seam);
            let curve = file.curve(start, side);
            let (o, up) = (file.point([0.0; 3]), file.add("DIRECTION('',(0.,1.,0.))"));
            let axis = file.add(&format!("AXIS1_PLACEMENT('',#{o},#{up})"));
            let surface = file.add(&format!("SURFACE_OF_REVOLUTION('',#{curve},#{axis})"));
            let row = vec![(first, true), (seam, true), (last, false), (seam, false)];
            faces.push(file.face(surface, &[row]));
        }
        faces
    }
}

fn number(x: f64) -> String {
    format!("{x:?}")
}

#[derive(Default)]
struct File {
    text: String,
    count: usize,
}

impl File {
    fn add(&mut self, body: &str) -> usize {
        self.count += 1;
        writeln!(self.text, "#{}={body};", self.count).unwrap();
        self.count
    }
    fn point(&mut self, p: P3) -> usize {
        self.add(&format!(
            "CARTESIAN_POINT('',({}))",
            p.map(number).join(",")
        ))
    }
    fn direction(&mut self, d: P3) -> usize {
        let long = d.iter().map(|x| x * x).sum::<f64>().sqrt();
        self.add(&format!(
            "DIRECTION('',({}))",
            d.map(|x| number(x / long)).join(",")
        ))
    }
    fn vertex(&mut self, p: P3) -> usize {
        let p = self.point(p);
        self.add(&format!("VERTEX_POINT('',#{p})"))
    }
    fn place(&mut self, o: P3, z: P3, x: P3) -> usize {
        let (o, z, x) = (self.point(o), self.direction(z), self.direction(x));
        self.add(&format!("AXIS2_PLACEMENT_3D('',#{o},#{z},#{x})"))
    }
    fn plane(&mut self, o: P3, z: P3, x: P3) -> usize {
        let place = self.place(o, z, x);
        self.add(&format!("PLANE('',#{place})"))
    }
    fn line(&mut self, o: P3, d: P3) -> usize {
        let (o, d) = (self.point(o), self.direction(d));
        let d = self.add(&format!("VECTOR('',#{d},1.)"));
        self.add(&format!("LINE('',#{o},#{d})"))
    }
    fn curve(&mut self, from: P3, side: &Side) -> usize {
        let z = from[2];
        match side {
            To(p) => self.line(from, [p[0] - from[0], p[1] - from[1], 0.0]),
            Arc(o, _, ccw) => {
                let up = if *ccw { 1.0 } else { -1.0 };
                let r = [from[0] - o[0], from[1] - o[1], 0.0];
                let place = self.place([o[0], o[1], z], [0.0, 0.0, up], r);
                self.add(&format!("CIRCLE('',#{place},{})", number(r[0].hypot(r[1]))))
            }
            Curve(row) => {
                let mut all = vec![self.point(from)];
                all.extend(row.iter().map(|p| self.point([p[0], p[1], z])));
                let spans = all.len() - 3;
                let ids: Vec<String> = all.iter().map(|id| format!("#{id}")).collect();
                let times: Vec<&str> = (0..=spans)
                    .map(|k| if k == 0 || k == spans { "4" } else { "1" })
                    .collect();
                let knots: Vec<String> = (0..=spans).map(|k| number(k as f64)).collect();
                self.add(&format!(
                    "B_SPLINE_CURVE_WITH_KNOTS('',3,({}),.UNSPECIFIED.,.F.,.F.,({}),({}),.UNSPECIFIED.)",
                    ids.join(","),
                    times.join(","),
                    knots.join(",")
                ))
            }
        }
    }
    fn edge(&mut self, a: usize, b: usize, curve: usize) -> usize {
        self.add(&format!("EDGE_CURVE('',#{a},#{b},#{curve},.T.)"))
    }
    fn face(&mut self, surface: usize, rows: &[Vec<(usize, bool)>]) -> usize {
        let mut bounds = Vec::new();
        for row in rows {
            let uses: Vec<String> = row
                .iter()
                .map(|(edge, forward)| {
                    let way = if *forward { "T" } else { "F" };
                    format!(
                        "#{}",
                        self.add(&format!("ORIENTED_EDGE('',*,*,#{edge},.{way}.)"))
                    )
                })
                .collect();
            let row = self.add(&format!("EDGE_LOOP('',({}))", uses.join(",")));
            bounds.push(format!(
                "#{}",
                self.add(&format!("FACE_BOUND('',#{row},.T.)"))
            ));
        }
        self.add(&format!(
            "ADVANCED_FACE('',({}),#{surface},.T.)",
            bounds.join(",")
        ))
    }
    fn close(mut self, faces: &[usize]) -> String {
        let faces: Vec<String> = faces.iter().map(|id| format!("#{id}")).collect();
        let shell = self.add(&format!("CLOSED_SHELL('',({}))", faces.join(",")));
        let solid = self.add(&format!("MANIFOLD_SOLID_BREP('part',#{shell})"));
        let mm = self.add("(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.))");
        let rad = self.add("(NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.))");
        let sr = self.add("(NAMED_UNIT(*) SI_UNIT($,.STERADIAN.) SOLID_ANGLE_UNIT())");
        let off = self.add(&format!(
            "UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-6),#{mm},'distance_accuracy_value','')"
        ));
        let context = self.add(&format!(
            "(GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#{off})) \
             GLOBAL_UNIT_ASSIGNED_CONTEXT((#{mm},#{rad},#{sr})) REPRESENTATION_CONTEXT('',''))"
        ));
        let place = self.place([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let shape = self.add(&format!(
            "ADVANCED_BREP_SHAPE_REPRESENTATION('part',(#{place},#{solid}),#{context})"
        ));
        let application = self.add("APPLICATION_CONTEXT('automotive design')");
        let mechanical = self.add(&format!("PRODUCT_CONTEXT('',#{application},'mechanical')"));
        let product = self.add(&format!("PRODUCT('part','part','',(#{mechanical}))"));
        let version = self.add(&format!("PRODUCT_DEFINITION_FORMATION('','',#{product})"));
        let design = self.add(&format!(
            "PRODUCT_DEFINITION_CONTEXT('part definition',#{application},'design')"
        ));
        let definition = self.add(&format!(
            "PRODUCT_DEFINITION('design','',#{version},#{design})"
        ));
        let own = self.add(&format!("PRODUCT_DEFINITION_SHAPE('','',#{definition})"));
        self.add(&format!("SHAPE_DEFINITION_REPRESENTATION(#{own},#{shape})"));
        format!(
            "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\nFILE_NAME('','2026-12-28T00:00:00',\
             (''),(''),'','','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN {{ 1 0 10303 214 1 1 1 1 }}'));\n\
             ENDSEC;\nDATA;\n{}ENDSEC;\nEND-ISO-10303-21;\n",
            self.text
        )
    }
}

fn exact(steps: &[Value]) -> EditSolid {
    let result = steps.last().unwrap()["id"].clone();
    let recipe = json!({"format": "catallax-recipe/6", "name": "part", "steps": steps,
        "result": result});
    let recipe = Recipe::parse(&recipe.to_string()).unwrap();
    let dec = &mut Decider::default();
    let built = catallax_features::evaluate(&recipe, dec).unwrap();
    EditSolid::of_model(&built.model, built.result, dec).unwrap()
}

/// How far a point is outside a part, below zero inside, by its profile.
fn signed(steps: &[[P2; 2]], height: Option<f64>, p: P3) -> f64 {
    let q = match height {
        Some(_) => [p[0], p[1]],
        None => [p[0].hypot(p[2]), p[1]],
    };
    let mut off = f64::INFINITY;
    let mut turns = 0.0;
    for [a, b] in steps {
        let d = [b[0] - a[0], b[1] - a[1]];
        let v = [q[0] - a[0], q[1] - a[1]];
        let s = ((v[0] * d[0] + v[1] * d[1]) / (d[0] * d[0] + d[1] * d[1])).clamp(0.0, 1.0);
        off = off.min((v[0] - s * d[0]).hypot(v[1] - s * d[1]));
        let w = [q[0] - b[0], q[1] - b[1]];
        turns += (v[0] * w[1] - v[1] * w[0]).atan2(v[0] * w[0] + v[1] * w[1]);
        if height.is_none() {
            // The other half of the section, across the axis.
            let (v, w) = ([q[0] + a[0], v[1]], [q[0] + b[0], w[1]]);
            turns -= (v[0] * w[1] - v[1] * w[0]).atan2(v[0] * w[0] + v[1] * w[1]);
        }
    }
    let inside = turns.abs() > PI;
    let flat = if inside { -off } else { off };
    let Some(height) = height else { return flat };
    let up = (-p[2]).max(p[2] - height);
    if flat <= 0.0 && up <= 0.0 {
        flat.max(up)
    } else {
        flat.max(0.0).hypot(up.max(0.0))
    }
}

/// The points along lines all through a solid at which it is not what `told`
/// says. `None` is too near the limit.
fn wrong(solid: &EditSolid, told: impl Fn(P3) -> Option<bool>) -> Vec<P3> {
    let dec = &mut Decider::default();
    let [low, high] = solid.bounds(dec).unwrap();
    let mut seed = 7u64;
    let mut next = |low: f64, high: f64| {
        seed = seed
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        low + (high - low) * ((seed >> 11) as f64 / (1u64 << 53) as f64)
    };
    let lines: Vec<[P3; 2]> = (0..160)
        .map(|_| {
            [
                std::array::from_fn(|i| next(low[i], high[i])),
                [(); 3].map(|()| next(-1.0, 1.0)),
            ]
        })
        .collect();
    let spans = solid.spans_inside(&lines, dec).unwrap();
    assert!(spans.iter().filter(|s| s.is_none()).count() < 20);
    let size = (0..3).map(|i| high[i] - low[i]).fold(0.0, f64::max);
    let mut out = Vec::new();
    for ([o, d], spans) in lines.iter().zip(spans) {
        let Some(spans) = spans else { continue };
        let long = d.iter().map(|x| x * x).sum::<f64>().sqrt();
        for k in -120..120 {
            let t = size * f64::from(k) / 120.0;
            let p: P3 = std::array::from_fn(|i| o[i] + t * d[i] / long);
            let inside = spans.iter().any(|[a, b]| (*a..*b).contains(&t));
            if told(p).is_some_and(|told| told != inside) {
                out.push(p);
            }
        }
    }
    out
}

/// A closed wall of a thickness, or a body moved by a distance.
#[derive(Clone, Copy, Debug)]
enum Ask {
    Wall(f64),
    Move(f64),
}
use Ask::{Move, Wall};

/// Builds each and holds it to the profile. The messages of those that are
/// refused or wrong come back.
fn judged(
    name: &str,
    part: &EditSolid,
    steps: &[[P2; 2]],
    height: Option<f64>,
    asks: &[Ask],
) -> Vec<String> {
    const NEAR: f64 = 2e-3;
    let id = StepId::new("wall").unwrap();
    let mut out = Vec::new();
    for ask in asks {
        let start = std::time::Instant::now();
        let dec = &mut Decider::default();
        let (built, work) = catallax_numbers::with_operation_budget(20_000_000, || match ask {
            Wall(thick) => part.shell(&[], *thick, &id, dec),
            Move(by) => part.offset(*by, &id, dec),
        });
        let took = start.elapsed().as_secs_f64();
        let said = match built {
            Err(refusal) => format!("{}: {}", refusal.code, refusal.detail),
            Ok(built) => {
                let off = wrong(&built, |p| {
                    let far = signed(steps, height, p);
                    match ask {
                        Wall(thick) => (far.abs() > NEAR && (far + thick).abs() > NEAR)
                            .then_some(far < 0.0 && far > -thick),
                        Move(by) => ((far - by).abs() > NEAR).then_some(far < *by),
                    }
                });
                if off.is_empty() {
                    String::new()
                } else {
                    format!("{} wrong points, {:?}", off.len(), &off[..off.len().min(3)])
                }
            }
        };
        println!("{name} {ask:?}: {took:.1} s, {} work {said}", work.used);
        if !said.is_empty() {
            out.push(format!("{name} {ask:?}: {said}"));
        }
    }
    out
}

/// A curve that leaves a flat top smoothly and comes back under it.
fn hook(by: f64) -> Drawn {
    let at = |x: f64, y: f64| [x + by, y];
    Drawn(vec![
        To(at(0.0, -8.0)),
        To(at(4.5, -8.0)),
        To(at(4.5, -0.74)),
        Curve(vec![at(5.5, -0.74), at(6.5, -0.74), at(7.0, -1.4)]),
        Curve(vec![at(12.0, -8.0), at(18.0, 0.0), at(12.0, 0.0)]),
        To(at(0.0, 0.0)),
    ])
}

/// A face and the one it goes on from smoothly may still cross elsewhere. The
/// flat top moved in by a millimetre runs into the hook that comes back under it.
#[test]
fn a_face_is_cut_along_the_one_it_goes_on_from() {
    let mut off = Vec::new();
    let drawn = hook(0.0);
    let part = drawn.imported(Some(20.0));
    let steps = drawn.steps(false);
    off.extend(judged(
        "hook",
        &part,
        &steps,
        Some(20.0),
        &[Wall(0.3), Wall(1.0), Move(-1.0)],
    ));
    let turned = hook(10.0);
    let part = turned.imported(None);
    off.extend(judged(
        "turned hook",
        &part,
        &turned.steps(true),
        None,
        &[Wall(0.3), Wall(1.0)],
    ));
    assert!(off.is_empty(), "{off:#?}");
}

/// A block with a side that goes in and out again through a narrow mouth.
fn grooved(side: Vec<P2>, from: f64) -> Drawn {
    Drawn(vec![
        To([0.0, 0.0]),
        To([30.0, 0.0]),
        To([30.0, from]),
        Curve(side),
        To([30.0, 20.0]),
        To([0.0, 20.0]),
    ])
}

/// A groove whose lips are round, its mouth 0.95 mm wide.
fn smooth_groove() -> Drawn {
    let side = vec![
        [30.0, 7.0],
        [30.6, 9.8],
        [28.0, 9.7],
        [16.0, 2.0],
        [16.0, 18.0],
        [28.0, 10.3],
        [30.6, 10.2],
        [30.0, 13.0],
        [30.0, 16.0],
    ];
    grooved(side, 4.0)
}

/// Grown past the mouth of a groove, the two sides of one turned face run into
/// each other. A ring-shaped hollow is left where the groove is wider.
#[test]
fn a_turned_face_is_cut_along_itself() {
    let sharp = grooved(vec![[16.0, 2.0], [16.0, 18.0], [30.0, 10.4]], 9.6);
    let mut off = Vec::new();
    for (name, drawn, asks) in [
        (
            "groove",
            smooth_groove(),
            vec![Move(0.4), Move(0.5), Move(0.7), Move(1.0)],
        ),
        ("sharp groove", sharp, vec![Move(0.3), Move(0.8), Move(1.2)]),
    ] {
        let part = drawn.imported(None);
        off.extend(judged(name, &part, &drawn.steps(true), None, &asks));
    }
    assert!(off.is_empty(), "{off:#?}");
}

/// A turned face moved past its axis ends on it in a point. A waist parts the
/// hollow in two, a round at the foot of a pin goes with the pin, and a ring
/// grown over its own hole has none.
#[test]
fn a_turned_face_ends_on_its_axis() {
    let mut off = Vec::new();
    let waist = Drawn(vec![
        To([5.0, -8.0]),
        To([5.0, -3.0]),
        Arc([5.0, 0.0], [5.0, 3.0], false),
        To([5.0, 8.0]),
        To([0.0, 8.0]),
        To([0.0, -8.0]),
    ]);
    let asks = [
        Wall(1.0),
        Wall(1.9),
        Wall(2.2),
        Wall(2.5),
        Wall(3.0),
        Move(-2.5),
    ];
    off.extend(judged(
        "waist",
        &waist.revolved(),
        &waist.steps(true),
        None,
        &asks,
    ));
    let pin = |second: bool| {
        let mut row = vec![
            To([20.0, 0.0]),
            To([20.0, 12.0]),
            To([4.0, 12.0]),
            Arc([4.0, 13.0], [3.0, 13.0], false),
            To([3.0, 30.0]),
        ];
        if second {
            row.extend([
                To([2.5, 30.0]),
                Arc([2.5, 31.0], [1.5, 31.0], false),
                To([1.5, 45.0]),
                To([0.0, 45.0]),
            ]);
        } else {
            row.push(To([0.0, 30.0]));
        }
        row.push(To([0.0, 0.0]));
        Drawn(row)
    };
    for (name, second, asks) in [
        ("pin", false, vec![Move(-2.9), Move(-3.5), Wall(3.5)]),
        ("two pins", true, vec![Wall(1.4), Wall(2.9), Wall(4.0)]),
    ] {
        let drawn = pin(second);
        off.extend(judged(
            name,
            &drawn.revolved(),
            &drawn.steps(true),
            None,
            &asks,
        ));
    }
    // Grown by more than its hole is wide, a bush has none: the pipes about the
    // two rims meet on the axis.
    let bush = Drawn(vec![
        To([10.0, 0.0]),
        To([10.0, 6.0]),
        To([2.0, 6.0]),
        To([2.0, 0.0]),
    ]);
    let asks = [Move(1.5), Move(2.5), Move(4.0), Wall(1.0)];
    off.extend(judged(
        "bush",
        &bush.revolved(),
        &bush.steps(true),
        None,
        &asks,
    ));
    let ring = Drawn(vec![
        Arc([5.0, 0.0], [1.0, 0.0], true),
        Arc([5.0, 0.0], [9.0, 0.0], true),
    ]);
    let part = exact(&[
        json!({"id": "part", "op": "torus", "major": "5", "minor": "4",
        "pose": {"rotation": ["0.5", "-0.5", "-0.5", "-0.5"], "translation": ["0", "0", "0"]}}),
    ]);
    off.extend(judged(
        "ring",
        &part,
        &ring.steps(true),
        None,
        &[Move(0.9), Move(1.35), Move(2.0)],
    ));
    assert!(off.is_empty(), "{off:#?}");
}

/// Two sides of one smooth skin that would meet are cut along each other: a neck
/// thinner than twice the wall stays solid, and what is wide beside it is
/// hollow. So are the pipes about the edges of a groove that closes when its
/// body is grown.
#[test]
fn a_skin_is_cut_along_itself() {
    let bulb = Drawn(vec![
        Curve(vec![[25.0, -8.0], [25.0, 8.0], [10.0, 0.0]]),
        To([10.0, -0.5]),
    ]);
    let mut off = Vec::new();
    let part = bulb.imported(Some(20.0));
    let asks = [Wall(0.15), Wall(0.5), Wall(1.0), Move(-1.0)];
    off.extend(judged("bulb", &part, &bulb.steps(false), Some(20.0), &asks));
    let groove = smooth_groove();
    let part = groove.imported(Some(12.0));
    let asks = [Move(0.4), Move(0.7), Move(1.0)];
    off.extend(judged(
        "drawn groove",
        &part,
        &groove.steps(false),
        Some(12.0),
        &asks,
    ));
    let part = bulb.imported(None);
    let asks = [Wall(0.15), Move(-0.15), Wall(0.5)];
    off.extend(judged("turned bulb", &part, &bulb.steps(true), None, &asks));
    assert!(off.is_empty(), "{off:#?}");
}

/// Two corners too tight for a wall are both looked at, whichever face comes
/// first. The figure is that of the tighter one, and a wall of it is made.
#[test]
fn the_smallest_limit_is_named_in_any_order() {
    let corner = |near: P2, at: P2, far: P2| {
        let toward = |p: P2| [0, 1].map(|i| p[i] + 0.8 * (at[i] - p[i]));
        Curve(vec![toward(near), toward(far), far])
    };
    // A corner of 5 mm at the lower right and one of 8 mm at the upper right, and
    // the same part with its sides listed from the other one on.
    let sides = vec![
        To([25.0, 0.0]),
        corner([25.0, 0.0], [30.0, 0.0], [30.0, 5.0]),
        To([30.0, 12.0]),
        corner([30.0, 12.0], [30.0, 20.0], [22.0, 20.0]),
        To([0.0, 20.0]),
        To([0.0, 0.0]),
    ];
    let mut turned = sides.clone();
    turned.rotate_left(3);
    let id = StepId::new("wall").unwrap();
    let largest = [sides, turned].map(|sides| {
        let drawn = Drawn(sides);
        let part = drawn.imported(Some(24.0));
        let dec = &mut Decider::default();
        let refusal = part.shell(&[], 6.0, &id, dec).unwrap_err();
        assert_eq!(refusal.code, "tolerant.too-thick");
        assert!(refusal.detail.contains("(29."), "{}", refusal.detail);
        let figure = refusal.detail.split("works is ").nth(1).unwrap();
        let most: f64 = figure.trim_end_matches(" mm").parse().unwrap();
        let off = judged(
            "corners",
            &part,
            &drawn.steps(false),
            Some(24.0),
            &[Wall(most)],
        );
        assert!(off.is_empty(), "{off:#?}");
        most
    });
    assert!((largest[0] - largest[1]).abs() < 1e-9, "{largest:?}");
}
