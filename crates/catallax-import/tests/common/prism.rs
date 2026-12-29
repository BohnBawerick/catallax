//! Upright parts written as STEP, each number as binary64 prints it.
#![allow(dead_code)]

/// A corner of an outline and, where the side after it is an arc, the arc's
/// centre and radius.
pub type Corner = ([f64; 2], Option<([f64; 2], f64)>);

/// A STEP file with one solid, its numbers written as binary64 prints them.
#[derive(Default)]
pub struct Part {
    lines: Vec<String>,
    faces: Vec<usize>,
}

impl Part {
    pub fn add(&mut self, entity: String) -> usize {
        self.lines.push(entity);
        self.lines.len()
    }

    pub fn triple(&mut self, kind: &str, p: [f64; 3]) -> usize {
        self.add(format!("{kind}('',({:?},{:?},{:?}))", p[0], p[1], p[2]))
    }

    pub fn vertex(&mut self, p: [f64; 3]) -> usize {
        let at = self.triple("CARTESIAN_POINT", p);
        self.add(format!("VERTEX_POINT('',#{at})"))
    }

    pub fn frame(&mut self, origin: [f64; 3], axis: [f64; 3], reference: [f64; 3]) -> usize {
        let origin = self.triple("CARTESIAN_POINT", origin);
        let axis = self.triple("DIRECTION", axis);
        let reference = self.triple("DIRECTION", reference);
        self.add(format!(
            "AXIS2_PLACEMENT_3D('',#{origin},#{axis},#{reference})"
        ))
    }

    /// The frame of an upright circle, cylinder or level plane.
    pub fn level(&mut self, x: f64, y: f64, z: f64) -> usize {
        self.frame([x, y, z], [0., 0., 1.], [1., 0., 0.])
    }

    pub fn line(&mut self, from: (usize, [f64; 3]), to: (usize, [f64; 3])) -> usize {
        let d: [f64; 3] = std::array::from_fn(|i| to.1[i] - from.1[i]);
        let length = d.iter().map(|c| c * c).sum::<f64>().sqrt();
        let origin = self.triple("CARTESIAN_POINT", from.1);
        let direction = self.triple("DIRECTION", d.map(|c| c / length));
        let vector = self.add(format!("VECTOR('',#{direction},1.)"));
        let line = self.add(format!("LINE('',#{origin},#{vector})"));
        self.add(format!("EDGE_CURVE('',#{},#{},#{line},.T.)", from.0, to.0))
    }

    pub fn arc(&mut self, from: usize, to: usize, centre: [f64; 3], radius: f64) -> usize {
        let frame = self.level(centre[0], centre[1], centre[2]);
        let circle = self.add(format!("CIRCLE('',#{frame},{radius:?})"));
        self.add(format!("EDGE_CURVE('',#{from},#{to},#{circle},.T.)"))
    }

    pub fn face(&mut self, surface: usize, bounds: &[Vec<(usize, bool)>], same: bool) {
        let flag = |yes: bool| if yes { "T" } else { "F" };
        let mut list = Vec::new();
        for (i, bound) in bounds.iter().enumerate() {
            let uses: Vec<String> = bound
                .iter()
                .map(|(edge, forward)| {
                    let entity = format!("ORIENTED_EDGE('',*,*,#{edge},.{}.)", flag(*forward));
                    format!("#{}", self.add(entity))
                })
                .collect();
            let ring = self.add(format!("EDGE_LOOP('',({}))", uses.join(",")));
            let kind = if i == 0 {
                "FACE_OUTER_BOUND"
            } else {
                "FACE_BOUND"
            };
            list.push(format!("#{}", self.add(format!("{kind}('',#{ring},.T.)"))));
        }
        let face = self.add(format!(
            "ADVANCED_FACE('',({}),#{surface},.{}.)",
            list.join(","),
            flag(same)
        ));
        self.faces.push(face);
    }

    /// A full upright cylinder wall between two rims, each a vertex, its place
    /// and its circle.
    pub fn wall(&mut self, low: Rim, high: Rim, radius: f64, outward: bool) {
        let seam = self.line((low.0, low.1), (high.0, high.1));
        let frame = self.level(low.1[0] - radius, low.1[1], low.1[2]);
        let surface = self.add(format!("CYLINDRICAL_SURFACE('',#{frame},{radius:?})"));
        let ring = [(low.2, true), (seam, true), (high.2, false), (seam, false)];
        let ring = ring.map(|(edge, forward)| (edge, forward == outward));
        self.face(surface, &[ring.to_vec()], outward);
    }

    pub fn rim(&mut self, x: f64, y: f64, z: f64, radius: f64) -> Rim {
        let at = [x + radius, y, z];
        let vertex = self.vertex(at);
        (vertex, at, self.arc(vertex, vertex, [x, y, z], radius))
    }

    /// The file, stating a length uncertainty of 1e-7 mm.
    pub fn finish(mut self) -> Vec<u8> {
        let faces: Vec<String> = self.faces.iter().map(|f| format!("#{f}")).collect();
        let shell = self.add(format!("CLOSED_SHELL('',({}))", faces.join(",")));
        self.add(format!("MANIFOLD_SOLID_BREP('',#{shell})"));
        let unit = self.add("(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.))".into());
        let stated = self.add(format!(
            "UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-07),#{unit},'distance_accuracy_value','')"
        ));
        self.add(format!(
            "(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#{stated}))GLOBAL_UNIT_ASSIGNED_CONTEXT((#{unit}))REPRESENTATION_CONTEXT('',''))"
        ));
        let mut text = String::from(
            "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\nFILE_NAME('','',(''),(''),'','','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\nENDSEC;\nDATA;\n",
        );
        for (i, line) in self.lines.iter().enumerate() {
            text.push_str(&format!("#{}={line};\n", i + 1));
        }
        text.push_str("ENDSEC;\nEND-ISO-10303-21;\n");
        text.into_bytes()
    }
}

pub type Rim = (usize, [f64; 3], usize);

/// An upright prism over a counterclockwise outline, with an optional round
/// hole through it at the origin.
pub fn prism(outline: &[Corner], height: f64, hole: Option<f64>) -> Vec<u8> {
    let mut part = Part::default();
    let n = outline.len();
    let mut rings = Vec::new();
    for z in [0., height] {
        let corners: Vec<_> = outline
            .iter()
            .map(|(p, _)| {
                let at = [p[0], p[1], z];
                (part.vertex(at), at)
            })
            .collect();
        let sides: Vec<usize> = (0..n)
            .map(|i| match outline[i].1 {
                None => part.line(corners[i], corners[(i + 1) % n]),
                Some((c, r)) => part.arc(corners[i].0, corners[(i + 1) % n].0, [c[0], c[1], z], r),
            })
            .collect();
        rings.push((corners, sides));
    }
    let posts: Vec<usize> = (0..n)
        .map(|i| part.line(rings[0].0[i], rings[1].0[i]))
        .collect();
    for i in 0..n {
        let j = (i + 1) % n;
        let surface = match outline[i].1 {
            None => {
                let (a, b) = (outline[i].0, outline[j].0);
                let (dx, dy) = (b[0] - a[0], b[1] - a[1]);
                let length = dx.hypot(dy);
                let frame = part.frame(
                    [(a[0] + b[0]) / 2., (a[1] + b[1]) / 2., 0.],
                    [dy / length, -dx / length, 0.],
                    [0., 0., 1.],
                );
                part.add(format!("PLANE('',#{frame})"))
            }
            Some((c, r)) => {
                let frame = part.level(c[0], c[1], 0.);
                part.add(format!("CYLINDRICAL_SURFACE('',#{frame},{r:?})"))
            }
        };
        let ring = vec![
            (rings[0].1[i], true),
            (posts[j], true),
            (rings[1].1[i], false),
            (posts[i], false),
        ];
        part.face(surface, &[ring], true);
    }
    let rims = hole.map(|r| [part.rim(0., 0., 0., r), part.rim(0., 0., height, r)]);
    for (level, z) in [(0, 0.), (1, height)] {
        let top = level == 1;
        let mut ring: Vec<_> = rings[level].1.iter().map(|&e| (e, top)).collect();
        if !top {
            ring.reverse();
        }
        let mut bounds = vec![ring];
        bounds.extend(rims.map(|rims| vec![(rims[level].2, !top)]));
        let frame = part.level(0., 0., z);
        let plane = part.add(format!("PLANE('',#{frame})"));
        part.face(plane, &bounds, top);
    }
    if let (Some([low, high]), Some(r)) = (rims, hole) {
        part.wall(low, high, r, false);
    }
    part.finish()
}
