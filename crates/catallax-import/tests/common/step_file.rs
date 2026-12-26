//! STEP files written by the tests, their numbers as binary64 prints them, the
//! way public parts are written.
#![allow(dead_code)]

pub type P = [f64; 3];

pub const Z: P = [0., 0., 1.];
pub const DOWN: P = [0., 0., -1.];
pub const X: P = [1., 0., 0.];
pub const Y: P = [0., 1., 0.];

/// A STEP file, its numbers written as binary64 prints them.
#[derive(Default)]
pub struct File {
    lines: Vec<String>,
}

impl File {
    pub fn add(&mut self, entity: String) -> usize {
        self.lines.push(entity);
        self.lines.len()
    }

    pub fn point(&mut self, p: P) -> usize {
        self.add(format!(
            "CARTESIAN_POINT('',({:?},{:?},{:?}))",
            p[0], p[1], p[2]
        ))
    }

    pub fn direction(&mut self, p: P) -> usize {
        self.add(format!("DIRECTION('',({:?},{:?},{:?}))", p[0], p[1], p[2]))
    }

    pub fn vertex(&mut self, p: P) -> usize {
        let at = self.point(p);
        self.add(format!("VERTEX_POINT('',#{at})"))
    }

    pub fn frame(&mut self, origin: P, axis: P, reference: P) -> usize {
        let (origin, axis, reference) = (
            self.point(origin),
            self.direction(axis),
            self.direction(reference),
        );
        self.add(format!(
            "AXIS2_PLACEMENT_3D('',#{origin},#{axis},#{reference})"
        ))
    }

    /// A surface or curve on a frame, such as `CIRCLE` with its radius.
    pub fn on(&mut self, kind: &str, frame: [P; 3], sizes: &str) -> usize {
        let frame = self.frame(frame[0], frame[1], frame[2]);
        let comma = if sizes.is_empty() { "" } else { "," };
        self.add(format!("{kind}('',#{frame}{comma}{sizes})"))
    }

    pub fn edge(&mut self, from: usize, to: usize, curve: usize) -> usize {
        self.edge_along(from, to, curve, true)
    }
    /// An edge, and whether it runs with its curve.
    pub fn edge_along(&mut self, from: usize, to: usize, curve: usize, same: bool) -> usize {
        self.add(format!(
            "EDGE_CURVE('',#{from},#{to},#{curve},{})",
            flag(same)
        ))
    }

    /// A curve with its straight copies in the parameters of its surfaces: for
    /// each the surface, where the copy is at zero, and which way it goes.
    pub fn with_copies(&mut self, curve: usize, copies: &[(usize, [f64; 2], [f64; 2])]) -> usize {
        let flat = self.add(
            "(GEOMETRIC_REPRESENTATION_CONTEXT(2)PARAMETRIC_REPRESENTATION_CONTEXT()\
             REPRESENTATION_CONTEXT('',''))"
                .into(),
        );
        let copies: Vec<String> = copies
            .iter()
            .map(|(surface, [u, v], [du, dv])| {
                let at = self.add(format!("CARTESIAN_POINT('',({u:?},{v:?}))"));
                let way = self.add(format!("DIRECTION('',({du:?},{dv:?}))"));
                let way = self.add(format!("VECTOR('',#{way},1.)"));
                let line = self.add(format!("LINE('',#{at},#{way})"));
                let shown = self.add(format!("DEFINITIONAL_REPRESENTATION('',(#{line}),#{flat})"));
                format!("#{}", self.add(format!("PCURVE('',#{surface},#{shown})")))
            })
            .collect();
        self.add(format!(
            "SURFACE_CURVE('',#{curve},({}),.PCURVE_S1.)",
            copies.join(",")
        ))
    }

    pub fn segment(&mut self, from: (usize, P), to: (usize, P)) -> usize {
        let d: P = std::array::from_fn(|i| to.1[i] - from.1[i]);
        let length = d.iter().map(|c| c * c).sum::<f64>().sqrt();
        let origin = self.point(from.1);
        let direction = self.direction(d.map(|c| c / length));
        let vector = self.add(format!("VECTOR('',#{direction},1.)"));
        let line = self.add(format!("LINE('',#{origin},#{vector})"));
        self.edge(from.0, to.0, line)
    }

    /// A whole circle about the z axis.
    pub fn rim(&mut self, z: f64, radius: f64) -> usize {
        let at = self.vertex([radius, 0., z]);
        let circle = self.on("CIRCLE", [[0., 0., z], Z, X], &format!("{radius:?}"));
        self.edge(at, at, circle)
    }

    pub fn face(&mut self, surface: usize, bounds: &[Vec<(usize, bool)>], same: bool) -> usize {
        self.face_closed(surface, bounds, None, same)
    }

    /// A face, and the point that closes it if it has one.
    pub fn face_closed(
        &mut self,
        surface: usize,
        bounds: &[Vec<(usize, bool)>],
        point: Option<P>,
        same: bool,
    ) -> usize {
        let mut list = Vec::new();
        if let Some(point) = point {
            let vertex = self.vertex(point);
            let ring = self.add(format!("VERTEX_LOOP('',#{vertex})"));
            let bound = self.add(format!("FACE_BOUND('',#{ring},.T.)"));
            list.push(format!("#{bound}"));
        }
        for bound in bounds {
            let uses: Vec<String> = bound
                .iter()
                .map(|&(edge, forward)| {
                    let id = self.add(format!("ORIENTED_EDGE('',*,*,#{edge},{})", flag(forward)));
                    format!("#{id}")
                })
                .collect();
            let ring = self.add(format!("EDGE_LOOP('',({}))", uses.join(",")));
            let bound = self.add(format!("FACE_BOUND('',#{ring},.T.)"));
            list.push(format!("#{bound}"));
        }
        self.add(format!(
            "ADVANCED_FACE('',({}),#{surface},{})",
            list.join(","),
            flag(same)
        ))
    }

    /// The faces of a box put somewhere by `place`, looking out of it, or into
    /// it: the low and the high end of x, then of y, then of z.
    pub fn block(&mut self, [low, high]: [P; 2], place: &dyn Fn(P) -> P, out: bool) -> Vec<usize> {
        let zero = place([0.; 3]);
        let along = |d: P| -> P {
            let end = place(d);
            std::array::from_fn(|k| end[k] - zero[k])
        };
        let corners: Vec<(usize, P)> = (0..8)
            .map(|i| {
                let at = |k: usize| if i >> k & 1 == 1 { high[k] } else { low[k] };
                let p = place(std::array::from_fn(at));
                (self.vertex(p), p)
            })
            .collect();
        let mut edges = std::collections::BTreeMap::new();
        let mut faces = Vec::new();
        for axis in 0..3 {
            let (u, v) = (1 << ((axis + 1) % 3), 1 << ((axis + 2) % 3));
            for side in [0, 1] {
                let base = side << axis;
                let mut ring = [base, base | u, base | u | v, base | v];
                if (side == 0) == out {
                    ring.reverse();
                }
                let bound = (0..4)
                    .map(|i| {
                        let (a, b) = (ring[i], ring[(i + 1) % 4]);
                        let key = (a.min(b), a.max(b));
                        let edge = *edges
                            .entry(key)
                            .or_insert_with(|| self.segment(corners[key.0], corners[key.1]));
                        (edge, a < b)
                    })
                    .collect();
                let mut normal = [0.; 3];
                normal[axis] = if (side == 1) == out { 1. } else { -1. };
                let mut reference = [0.; 3];
                reference[(axis + 1) % 3] = 1.;
                let plane = [corners[base].1, along(normal), along(reference)];
                let plane = self.on("PLANE", plane, "");
                faces.push(self.face(plane, &[bound], true));
            }
        }
        faces
    }

    /// A solid with hollows, each given by its faces as those of a solid of its
    /// own.
    pub fn hollowed(mut self, outer: &[usize], hollows: &[Vec<usize>]) -> Vec<u8> {
        let outer = self.shell(outer);
        let voids: Vec<String> = hollows
            .iter()
            .map(|faces| {
                let shell = self.shell(faces);
                let turned = self.add(format!("ORIENTED_CLOSED_SHELL('',*,#{shell},.F.)"));
                format!("#{turned}")
            })
            .collect();
        self.add(format!(
            "BREP_WITH_VOIDS('',#{outer},({}))",
            voids.join(",")
        ));
        self.finish()
    }

    pub fn shell(&mut self, faces: &[usize]) -> usize {
        let faces: Vec<String> = faces.iter().map(|face| format!("#{face}")).collect();
        self.add(format!("CLOSED_SHELL('',({}))", faces.join(",")))
    }

    pub fn solid(mut self, faces: &[usize]) -> Vec<u8> {
        let shell = self.shell(faces);
        self.add(format!("MANIFOLD_SOLID_BREP('',#{shell})"));
        self.finish()
    }

    pub fn finish(mut self) -> Vec<u8> {
        let unit = self.add("(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.))".into());
        let angle = self.add("(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.))".into());
        let spread = self.add(format!(
            "UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-07),#{unit},'distance_accuracy_value','')"
        ));
        self.add(format!(
            "(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#{spread}))\
             GLOBAL_UNIT_ASSIGNED_CONTEXT((#{unit},#{angle}))REPRESENTATION_CONTEXT('',''))"
        ));
        let mut out = String::from(
            "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\nFILE_NAME('','',(''),(''),'','','');\n\
             FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\nENDSEC;\nDATA;\n",
        );
        for (i, line) in self.lines.iter().enumerate() {
            out.push_str(&format!("#{}={line};\n", i + 1));
        }
        out.push_str("ENDSEC;\nEND-ISO-10303-21;\n");
        out.into_bytes()
    }
}

pub fn flag(yes: bool) -> &'static str {
    if yes { ".T." } else { ".F." }
}
