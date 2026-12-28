//! Parts drawn once as a profile in a plane, and walls and moves of them.
//!
//! The solid is made from the profile by a STEP file written here or by exact
//! steps, and the result is held to the definition by the profile alone: a point
//! belongs to a wall where it is inside and no farther from the profile than the
//! thickness.
#![allow(dead_code)]

use catallax_import::tolerant::edit::EditSolid;
use catallax_import::tolerant::opened::open_step;
use catallax_numbers::Decider;
use catallax_recipe::{FaceRef, Recipe, StepId};
use serde_json::{Value, json};
use std::f64::consts::{PI, TAU};
use std::fmt::Write;

pub type P2 = [f64; 2];
pub type P3 = [f64; 3];

/// Where a part is put and how large: turned by the rows, moved, and grown first.
#[derive(Clone, Copy, Debug)]
pub struct Pose {
    pub rows: [P3; 3],
    pub shift: P3,
    pub size: f64,
}

impl Default for Pose {
    fn default() -> Self {
        Self {
            rows: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
            shift: [0.0; 3],
            size: 1.0,
        }
    }
}

impl Pose {
    /// The axis that the part is turned about, y as it is drawn, put along a
    /// direction.
    pub fn along(axis: P3, shift: P3, size: f64) -> Self {
        let unit = |v: P3| {
            let long = v.iter().map(|x| x * x).sum::<f64>().sqrt();
            v.map(|x| x / long)
        };
        let cross = |a: P3, b: P3| {
            [
                a[1] * b[2] - a[2] * b[1],
                a[2] * b[0] - a[0] * b[2],
                a[0] * b[1] - a[1] * b[0],
            ]
        };
        let y = unit(axis);
        let aside = if y[0].abs() < 0.9 {
            [1.0, 0.0, 0.0]
        } else {
            [0.0, 0.0, 1.0]
        };
        let z = unit(cross(aside, y));
        let x = cross(y, z);
        Self {
            rows: std::array::from_fn(|i| [x[i], y[i], z[i]]),
            shift,
            size,
        }
    }
    fn way(&self, d: P3) -> P3 {
        self.rows.map(|r| r[0] * d[0] + r[1] * d[1] + r[2] * d[2])
    }
    pub fn point(&self, p: P3) -> P3 {
        let q = self.way(p);
        [0, 1, 2].map(|i| self.size * q[i] + self.shift[i])
    }
    fn back(&self, p: P3) -> P3 {
        let q = [0, 1, 2].map(|i| (p[i] - self.shift[i]) / self.size);
        [0, 1, 2].map(|j| (0..3).map(|i| self.rows[i][j] * q[i]).sum())
    }
}

/// How a file states the faces that are turned.
#[derive(Clone, Copy, Debug, Default)]
pub struct Stated {
    /// The axis against the way the part is drawn.
    pub down: bool,
    /// A straight side as a cone and not as a line that is turned.
    pub cones: bool,
}

/// One side of a profile, from where the last one ends.
#[derive(Clone)]
pub enum Side {
    To(P2),
    /// A clamped cubic with even knots, by its controls after the first.
    Curve(Vec<P2>),
    /// An arc about a point, against the clock where it says so.
    Arc(P2, P2, bool),
}
pub use Side::{Arc, Curve, To};

/// A closed profile, its inside on the left. The first point is where the last
/// side ends.
pub struct Drawn(pub Vec<Side>);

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
    pub fn steps(&self, turned: bool) -> Vec<[P2; 2]> {
        self.steps_without(turned, &[])
    }

    /// [`Self::steps`] without some of the sides.
    fn steps_without(&self, turned: bool, open: &[usize]) -> Vec<[P2; 2]> {
        let mut out = Vec::new();
        for (i, (from, side)) in self.sides().enumerate() {
            if open.contains(&i) {
                continue;
            }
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
    pub fn revolved(&self) -> EditSolid {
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
    pub fn imported(&self, height: Option<f64>) -> EditSolid {
        let mut file = File::default();
        let shell = match height {
            Some(height) => self.drawn_out(&mut file, height),
            None => self.turned(&mut file, Stated::default()),
        };
        opened(&file.close(&shell))
    }

    /// The STEP file of the part turned about its axis, somewhere in space.
    pub fn file(&self, stated: Stated, pose: Pose) -> String {
        let mut file = File {
            pose,
            ..File::default()
        };
        let shell = self.turned(&mut file, stated);
        file.close(&shell)
    }

    /// The face of a side, by a point of it.
    pub fn face(&self, side: usize, pose: &Pose) -> FaceRef {
        let (from, own) = self.sides().nth(side).expect("a side");
        let q = match own {
            To(to) => [0, 1].map(|i| 0.5 * (from[i] + to[i])),
            Curve(row) => {
                let all: Vec<P2> = std::iter::once(from).chain(row.iter().copied()).collect();
                cubic(&all, 0.5)
            }
            Arc(..) => panic!("no arc is opened"),
        };
        let p = pose.point([q[0] * 0.8, q[1], q[0] * 0.6]);
        serde_json::from_value(json!({"near": p.map(|x| x.to_string())})).unwrap()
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

    fn turned(&self, file: &mut File, stated: Stated) -> Vec<usize> {
        let sides: Vec<(P2, &Side)> = self.sides().collect();
        // A corner at the end of every side, and a circle there off the axis.
        let rings: Vec<(usize, Option<usize>)> = sides
            .iter()
            .map(|(p, _)| {
                let v = file.vertex([p[0], p[1], 0.0]);
                let ring = (p[0] > 0.0).then(|| {
                    let place = file.place([0.0, p[1], 0.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]);
                    let circle = file.circle(place, p[0]);
                    file.edge(v, v, circle)
                });
                (v, ring)
            })
            .collect();
        let mut faces = Vec::new();
        for (i, (p, side)) in sides.iter().enumerate() {
            let [(v, first), (w, last)] = [rings[i], rings[(i + 1) % sides.len()]];
            let ends = [first, last];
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
                    .filter_map(|(ring, way)| Some(vec![((*ring)?, way)]))
                    .collect();
                faces.push(file.face(surface, &rows));
                continue;
            }
            let start = [p[0], p[1], 0.0];
            let seam = file.curve(start, side);
            let seam = file.edge(v, w, seam);
            // A normal away from the axis is the way out where the side goes up.
            let up = q[1] > p[1];
            let slanted = matches!(side, To(_)) && (p[0] - q[0]).abs() > 1e-12;
            let (surface, same) = if stated.cones && slanted {
                (file.cone(*p, q), up)
            } else {
                let curve = file.curve(start, side);
                let way = if stated.down { -1.0 } else { 1.0 };
                let (o, d) = (file.point([0.0; 3]), file.direction([0.0, way, 0.0]));
                let axis = file.add(&format!("AXIS1_PLACEMENT('',#{o},#{d})"));
                let surface = file.add(&format!("SURFACE_OF_REVOLUTION('',#{curve},#{axis})"));
                (surface, !stated.down)
            };
            let row = [
                first.map(|edge| (edge, true)),
                Some((seam, true)),
                last.map(|edge| (edge, false)),
                Some((seam, false)),
            ];
            let row = row.into_iter().flatten().collect();
            faces.push(file.face_on(surface, &[row], same));
        }
        faces
    }
}

fn number(x: f64) -> String {
    format!("{x:?}")
}

/// A STEP file with a part opened as a solid.
pub fn opened(bytes: &str) -> EditSolid {
    let sha256 = catallax_import::sha256_hex(bytes.as_bytes());
    let step = StepId::new("part").unwrap();
    let dec = &mut Decider::default();
    let opened = open_step(bytes.as_bytes(), &sha256, &step, Default::default(), dec).unwrap();
    EditSolid::of_opened(&opened, &step, None, dec).unwrap()
}

#[derive(Default)]
struct File {
    text: String,
    count: usize,
    pose: Pose,
}

impl File {
    fn add(&mut self, body: &str) -> usize {
        self.count += 1;
        writeln!(self.text, "#{}={body};", self.count).unwrap();
        self.count
    }
    fn point(&mut self, p: P3) -> usize {
        let p = self.pose.point(p);
        self.add(&format!(
            "CARTESIAN_POINT('',({}))",
            p.map(number).join(",")
        ))
    }
    fn direction(&mut self, d: P3) -> usize {
        let d = self.pose.way(d);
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
    fn circle(&mut self, place: usize, r: f64) -> usize {
        let r = number(r * self.pose.size);
        self.add(&format!("CIRCLE('',#{place},{r})"))
    }
    /// A cone about the axis through two places of a profile, opening along its
    /// own axis as STEP has it.
    fn cone(&mut self, p: P2, q: P2) -> usize {
        let (wide, thin) = if p[0] > q[0] { (p, q) } else { (q, p) };
        let way = [0.0, (wide[1] - thin[1]).signum(), 0.0];
        let place = self.place([0.0, wide[1], 0.0], way, [1.0, 0.0, 0.0]);
        let angle = (wide[0] - thin[0]).atan2((wide[1] - thin[1]).abs());
        let r = number(wide[0] * self.pose.size);
        self.add(&format!(
            "CONICAL_SURFACE('',#{place},{r},{})",
            number(angle)
        ))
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
                self.circle(place, r[0].hypot(r[1]))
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
        self.face_on(surface, rows, true)
    }
    /// A face whose way out is the surface's own normal, or not.
    fn face_on(&mut self, surface: usize, rows: &[Vec<(usize, bool)>], same: bool) -> usize {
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
        let same = if same { "T" } else { "F" };
        self.add(&format!(
            "ADVANCED_FACE('',({}),#{surface},.{same}.)",
            bounds.join(",")
        ))
    }
    fn close(mut self, faces: &[usize]) -> String {
        self.pose = Pose::default();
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

pub fn exact(steps: &[Value]) -> EditSolid {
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
pub enum Ask {
    Wall(f64),
    Move(f64),
    /// A wall with the faces of some sides open.
    Open(&'static [usize], f64),
}
pub use Ask::{Move, Open, Wall};

/// Builds each and holds it to the profile. The messages of those that are
/// refused or wrong come back.
pub fn judged(
    name: &str,
    part: &EditSolid,
    drawn: &Drawn,
    height: Option<f64>,
    asks: &[Ask],
) -> Vec<String> {
    judged_at(name, part, (drawn, &Pose::default()), height, asks)
}

/// [`judged`] for a part somewhere in space. The distances are those of the part
/// as it is drawn, and grow with it.
pub fn judged_at(
    name: &str,
    part: &EditSolid,
    (drawn, pose): (&Drawn, &Pose),
    height: Option<f64>,
    asks: &[Ask],
) -> Vec<String> {
    const NEAR: f64 = 2e-3;
    let id = StepId::new("wall").unwrap();
    let steps = drawn.steps(height.is_none());
    let mut out = Vec::new();
    for ask in asks {
        let start = std::time::Instant::now();
        let dec = &mut Decider::default();
        let size = pose.size;
        let (built, work) = catallax_numbers::with_operation_budget(20_000_000, || match ask {
            Wall(thick) => part.shell(&[], thick * size, &id, dec),
            Move(by) => part.offset(by * size, &id, dec),
            Open(sides, thick) => {
                let open: Vec<FaceRef> = sides.iter().map(|i| drawn.face(*i, pose)).collect();
                part.shell(&open, thick * size, &id, dec)
            }
        });
        let took = start.elapsed().as_secs_f64();
        let said = match built {
            Err(refusal) => format!("{}: {}", refusal.code, refusal.detail),
            Ok(built) => {
                let kept = match ask {
                    Open(sides, _) => drawn.steps_without(height.is_none(), sides),
                    _ => steps.clone(),
                };
                let off = wrong(&built, |p| {
                    let p = pose.back(p);
                    let far = signed(&steps, height, p);
                    match ask {
                        Wall(thick) => (far.abs() > NEAR && (far + thick).abs() > NEAR)
                            .then_some(far < 0.0 && far > -thick),
                        Move(by) => ((far - by).abs() > NEAR).then_some(far < *by),
                        Open(_, thick) => {
                            let near = signed(&kept, height, p).abs();
                            (far.abs() > NEAR && (near - thick).abs() > NEAR)
                                .then_some(far < 0.0 && near < *thick)
                        }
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
