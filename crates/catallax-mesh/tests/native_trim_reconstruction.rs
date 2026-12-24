//! Native faces whose coarse display needs its trim rebuilt from the source
//! geometry. Each fixture is a small public shape of the kind the display
//! used to leave out, with the reason in its test's comment.
#[path = "../../catallax-topology/tests/common/periodic.rs"]
#[allow(dead_code)]
mod bore;
#[path = "../../catallax-topology/tests/common/analytic.rs"]
#[allow(dead_code)]
mod quarter;

use catallax_import::{sha256_hex, tolerant};
use catallax_mesh::{
    PreviewMesh, PreviewOmission, PreviewOptions, Triangle, preview_step, preview_tolerant_body,
};
use catallax_numbers::{Decider, Rational, with_operation_budget};

type P = [f64; 3];

/// STEP text for a few entities, numbered in the order they are added.
#[derive(Default)]
struct Step {
    entities: Vec<String>,
}

fn real(value: f64) -> String {
    assert!(value.is_finite());
    let text = format!("{value}");
    if text.contains('.') {
        text
    } else {
        format!("{text}.")
    }
}

fn coordinates(p: P) -> String {
    format!("({},{},{})", real(p[0]), real(p[1]), real(p[2]))
}

fn references(ids: &[usize]) -> String {
    ids.iter()
        .map(|id| format!("#{id}"))
        .collect::<Vec<_>>()
        .join(",")
}

impl Step {
    fn add(&mut self, entity: impl Into<String>) -> usize {
        self.entities.push(entity.into());
        self.entities.len()
    }
    fn point(&mut self, p: P) -> usize {
        self.add(format!("CARTESIAN_POINT('',{})", coordinates(p)))
    }
    fn placement(&mut self, origin: P, axis: P, reference: P) -> usize {
        let origin = self.point(origin);
        let axis = self.add(format!("DIRECTION('',{})", coordinates(axis)));
        let reference = self.add(format!("DIRECTION('',{})", coordinates(reference)));
        self.add(format!(
            "AXIS2_PLACEMENT_3D('',#{origin},#{axis},#{reference})"
        ))
    }
    fn plane(&mut self, origin: P, normal: P) -> usize {
        let reference = if normal[0].abs() < 0.5 {
            [1.0, 0.0, 0.0]
        } else {
            [0.0, 0.0, 1.0]
        };
        let placement = self.placement(origin, normal, reference);
        self.add(format!("PLANE('',#{placement})"))
    }
    fn vertex(&mut self, p: P) -> usize {
        let point = self.point(p);
        self.add(format!("VERTEX_POINT('',#{point})"))
    }
    fn edge(&mut self, start: usize, end: usize, curve: usize) -> usize {
        self.add(format!("EDGE_CURVE('',#{start},#{end},#{curve},.T.)"))
    }
    fn line(&mut self, a: P, b: P) -> usize {
        let origin = self.point(a);
        let d: P = std::array::from_fn(|i| b[i] - a[i]);
        let length = d.iter().fold(0.0f64, |n, v| n.hypot(*v));
        let direction = self.add(format!(
            "DIRECTION('',{})",
            coordinates(d.map(|v| v / length))
        ));
        let vector = self.add(format!("VECTOR('',#{direction},{})", real(length)));
        self.add(format!("LINE('',#{origin},#{vector})"))
    }
    fn circle(&mut self, center: P, normal: P, radius: f64) -> usize {
        self.arc(center, normal, [1.0, 0.0, 0.0], radius)
    }
    fn arc(&mut self, center: P, normal: P, reference: P, radius: f64) -> usize {
        let placement = self.placement(center, normal, reference);
        self.add(format!("CIRCLE('',#{placement},{})", real(radius)))
    }
    fn sphere(&mut self, radius: f64) -> usize {
        let placement = self.placement([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        self.add(format!(
            "SPHERICAL_SURFACE('',#{placement},{})",
            real(radius)
        ))
    }
    fn bound(&mut self, uses: &[(usize, bool)], outer: bool) -> usize {
        let oriented: Vec<_> = uses
            .iter()
            .map(|&(edge, forward)| {
                self.add(format!(
                    "ORIENTED_EDGE('',*,*,#{edge},{})",
                    if forward { ".T." } else { ".F." }
                ))
            })
            .collect();
        let edge_loop = self.add(format!("EDGE_LOOP('',({}))", references(&oriented)));
        self.add(format!(
            "{}('',#{edge_loop},.T.)",
            if outer {
                "FACE_OUTER_BOUND"
            } else {
                "FACE_BOUND"
            }
        ))
    }
    fn vertex_bound(&mut self, vertex: usize) -> usize {
        let vertex_loop = self.add(format!("VERTEX_LOOP('',#{vertex})"));
        self.add(format!("FACE_BOUND('',#{vertex_loop},.T.)"))
    }
    fn face(&mut self, bounds: &[usize], surface: usize, same_sense: bool) -> usize {
        self.add(format!(
            "ADVANCED_FACE('',({}),#{surface},{})",
            references(bounds),
            if same_sense { ".T." } else { ".F." }
        ))
    }
    fn solid(mut self, faces: &[usize], metre: bool) -> String {
        let shell = self.add(format!("CLOSED_SHELL('',({}))", references(faces)));
        let root = self.add(format!("MANIFOLD_SOLID_BREP('',#{shell})"));
        self.document(root, "ADVANCED_BREP_SHAPE_REPRESENTATION", metre)
    }
    fn surfaces(mut self, faces: &[usize], closed: bool) -> String {
        let shell = self.add(format!(
            "{}('',({}))",
            if closed { "CLOSED_SHELL" } else { "OPEN_SHELL" },
            references(faces)
        ));
        let root = self.add(format!("SHELL_BASED_SURFACE_MODEL('',(#{shell}))"));
        self.document(root, "MANIFOLD_SURFACE_SHAPE_REPRESENTATION", false)
    }
    fn document(mut self, root: usize, representation: &str, metre: bool) -> String {
        let unit = self.add(if metre {
            "( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT($,.METRE.) )"
        } else {
            "( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.) )"
        });
        let context = self.add(format!(
            "( GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNIT_ASSIGNED_CONTEXT((#{unit})) REPRESENTATION_CONTEXT('','') )"
        ));
        self.add(format!("{representation}('',(#{root}),#{context})"));
        let mut text = String::from(
            "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION(('native trim'),'2;1');\nFILE_NAME('trim.step','',(''),(''),'','','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\nENDSEC;\nDATA;\n",
        );
        for (index, entity) in self.entities.iter().enumerate() {
            text.push_str(&format!("#{}={entity};\n", index + 1));
        }
        text.push_str("ENDSEC;\nEND-ISO-10303-21;\n");
        text
    }
}

fn import(source: &str) -> tolerant::admission::TolerantImport {
    let bytes = source.as_bytes();
    let (import, work) = with_operation_budget(20_000_000, || {
        tolerant::admission::import_step(
            bytes,
            &sha256_hex(bytes),
            Default::default(),
            &mut Decider::default(),
        )
    });
    assert!(!work.exhausted);
    import.unwrap()
}

fn preview(
    import: &tolerant::admission::TolerantImport,
    options: &PreviewOptions,
) -> PreviewMesh<String, String> {
    let (preview, work) = with_operation_budget(100_000_000, || {
        preview_tolerant_body(import, 0, options, &mut Decider::default())
    });
    assert!(!work.exhausted);
    preview.unwrap()
}

/// Opens a file as the census does, and previews its one native body.
fn open_and_preview(source: &str, options: &PreviewOptions) -> PreviewMesh<String, String> {
    use catallax_import::tolerant::opened::{BodyView, open_step};
    let bytes = source.as_bytes();
    let (opened, work) = with_operation_budget(20_000_000, || {
        open_step(
            bytes,
            &sha256_hex(bytes),
            &catallax_recipe::StepId::new("import").unwrap(),
            Default::default(),
            &mut Decider::default(),
        )
    });
    assert!(!work.exhausted);
    let opened = opened.unwrap();
    let Some(BodyView::Tolerant { import, body }) = opened.body(0) else {
        panic!("the shape opens as a native body");
    };
    let (preview, work) = with_operation_budget(100_000_000, || {
        preview_tolerant_body(import, body, options, &mut Decider::default())
    });
    assert!(!work.exhausted);
    preview.unwrap()
}

fn corners(mesh: &PreviewMesh<String, String>, triangle: &Triangle<String>) -> [P; 3] {
    triangle.vertices.map(|index| mesh.positions[index])
}

fn area(mesh: &PreviewMesh<String, String>, face: &str) -> f64 {
    let face = mesh.faces.iter().find(|f| f.face == face).unwrap();
    mesh.triangles[face.triangles.clone()]
        .iter()
        .map(|triangle| {
            let [a, b, c] = corners(mesh, triangle);
            let u: P = std::array::from_fn(|i| b[i] - a[i]);
            let v: P = std::array::from_fn(|i| c[i] - a[i]);
            let n = [
                u[1] * v[2] - u[2] * v[1],
                u[2] * v[0] - u[0] * v[2],
                u[0] * v[1] - u[1] * v[0],
            ];
            n[0].hypot(n[1]).hypot(n[2]) * 0.5
        })
        .sum()
}

fn volume(mesh: &PreviewMesh<String, String>) -> f64 {
    mesh.triangles
        .iter()
        .map(|triangle| {
            let [a, b, c] = corners(mesh, triangle);
            (a[0] * (b[1] * c[2] - b[2] * c[1])
                + a[1] * (b[2] * c[0] - b[0] * c[2])
                + a[2] * (b[0] * c[1] - b[1] * c[0]))
                / 6.0
        })
        .sum()
}

/// A planar face bounded by two straight degree-one splines between the same
/// two vertices, 1.5 um apart. Admission welds them into one edge, so the
/// face's boundary runs out along it and back: it has no area at all.
fn welded_digon(step: &mut Step, at: P) -> usize {
    let plane = step.plane(at, [0.0, 0.0, 1.0]);
    let a = at;
    let b = [at[0] + 0.2, at[1] + 0.01, at[2]];
    let [start, end] = [step.vertex(a), step.vertex(b)];
    let there = [step.point(a), step.point(b)];
    let out = step.add(format!(
        "B_SPLINE_CURVE_WITH_KNOTS('',1,(#{},#{}),.UNSPECIFIED.,.F.,.F.,(2,2),(0.,1.),.UNSPECIFIED.)",
        there[0], there[1]
    ));
    let back = [
        step.point([b[0], b[1] + 0.0015, b[2]]),
        step.point([a[0], a[1] + 0.0015, a[2]]),
    ];
    let back = step.add(format!(
        "B_SPLINE_CURVE_WITH_KNOTS('',1,(#{},#{}),.UNSPECIFIED.,.F.,.F.,(2,2),(0.,1.),.UNSPECIFIED.)",
        back[0], back[1]
    ));
    let out = step.edge(start, end, out);
    let back = step.edge(end, start, back);
    let bound = step.bound(&[(out, true), (back, true)], false);
    step.add(format!("FACE_SURFACE('',(#{bound}),#{plane},.T.)"))
}

/// The face is left out of the body's face set before any sampling, so the
/// preview's first pass draws the body. It used to fail the face there and
/// at five coarse grids before leaving it out.
#[test]
fn a_welded_digon_with_no_area_draws_only_its_edge() {
    let mut step = Step::default();
    let digon = welded_digon(&mut step, [1.0, 2.0, 0.0]);
    let import = import(&step.surfaces(&[digon], true));
    let (view, work) = with_operation_budget(100_000_000, || {
        preview_tolerant_body(
            &import,
            0,
            &PreviewOptions::default(),
            &mut Decider::default(),
        )
    });
    let view = view.unwrap();
    eprintln!("digon preview work {}", work.used);
    assert!(work.used < 1_000, "preview work {}", work.used);
    assert!(view.faces.is_empty() && view.triangles.is_empty());
    // The view itself names the face it does without.
    let [PreviewOmission::Face { face, reason }] = view.omitted.as_slice() else {
        panic!("one face left out: {:?}", view.omitted);
    };
    assert_eq!(face, &format!("#{digon}"));
    assert_eq!(reason.code, "mesh.preview-face-without-area");
    let [edge] = view.edges.as_slice() else {
        panic!("one welded edge: {:?}", view.edges);
    };
    let length: f64 = edge
        .vertices
        .windows(2)
        .map(|pair| {
            let [a, b] = [view.positions[pair[0]], view.positions[pair[1]]];
            (a[0] - b[0]).hypot(a[1] - b[1]).hypot(a[2] - b[2])
        })
        .sum();
    assert!(
        (length - 0.2f64.hypot(0.01)).abs() < 1e-6,
        "length {length}"
    );
}

/// Control points of a closed curve: the corners of a regular pentagon.
fn pentagon(radius: f64, y: f64) -> [P; 5] {
    std::array::from_fn(|k| {
        let angle = std::f64::consts::TAU * k as f64 / 5.0;
        [radius * angle.cos(), y, radius * angle.sin()]
    })
}

/// Dense points of a uniform periodic cubic B-spline in the XZ plane.
fn periodic_cubic(controls: &[P; 5]) -> Vec<[f64; 2]> {
    let mut points = Vec::new();
    for span in 0..5 {
        let q = |k: usize| controls[(span + k) % 5];
        for step in 0..400 {
            let t = f64::from(step) / 400.0;
            let w = [
                (1.0 - t).powi(3),
                3.0 * t.powi(3) - 6.0 * t * t + 4.0,
                -3.0 * t.powi(3) + 3.0 * t * t + 3.0 * t + 1.0,
                t.powi(3),
            ];
            points.push([0, 2].map(|axis| (0..4).map(|k| w[k] * q(k)[axis]).sum::<f64>() / 6.0));
        }
    }
    points
}

/// The area inside a uniform periodic cubic B-spline in the XZ plane.
fn periodic_cubic_area(controls: &[P; 5]) -> f64 {
    let points = periodic_cubic(controls);
    (0..points.len())
        .map(|i| {
            let [a, b] = [points[i], points[(i + 1) % points.len()]];
            a[0] * b[1] - b[0] * a[1]
        })
        .sum::<f64>()
        .abs()
        * 0.5
}

/// The length of a uniform periodic cubic B-spline in the XZ plane.
fn periodic_cubic_length(controls: &[P; 5]) -> f64 {
    let points = periodic_cubic(controls);
    (0..points.len())
        .map(|i| {
            let [a, b] = [points[i], points[(i + 1) % points.len()]];
            (a[0] - b[0]).hypot(a[1] - b[1])
        })
        .sum()
}

/// A tube whose wall is one periodic cubic B-spline, closed along U with the
/// last three control rows repeating the first three, between two closed
/// spline rims. Its trims meet the parameter seam at both rims, and read as
/// open lines the wall has no inside to draw.
#[test]
fn a_closed_periodic_spline_band_draws_between_its_rims() {
    let height = 8.0;
    let mut step = Step::default();
    let knots = "(2,1,1,1,1,1,1,1,1,2)";
    let values = "(-0.4,-0.2,0.,0.2,0.4,0.6,0.8,1.,1.2,1.4)";
    let rows = [pentagon(10.0, 0.0), pentagon(10.0, height)];
    let controls: Vec<[usize; 2]> = (0..8)
        .map(|i| [step.point(rows[0][i % 5]), step.point(rows[1][i % 5])])
        .collect();
    let net = controls
        .iter()
        .map(|[a, b]| format!("(#{a},#{b})"))
        .collect::<Vec<_>>()
        .join(",");
    let wall = step.add(format!(
        "B_SPLINE_SURFACE_WITH_KNOTS('',3,1,({net}),.UNSPECIFIED.,.T.,.F.,.F.,{knots},(2,2),{values},(0.,1.),.UNSPECIFIED.)"
    ));
    let mut rims = Vec::new();
    for row in &rows {
        let points: Vec<usize> = (0..8).map(|i| step.point(row[i % 5])).collect();
        let curve = step.add(format!(
            "B_SPLINE_CURVE_WITH_KNOTS('',3,({}),.UNSPECIFIED.,.T.,.F.,{knots},{values},.UNSPECIFIED.)",
            references(&points)
        ));
        let start: P = std::array::from_fn(|i| (row[0][i] + 4.0 * row[1][i] + row[2][i]) / 6.0);
        let vertex = step.vertex(start);
        let edge = step.edge(vertex, vertex, curve);
        rims.push(edge);
    }
    let lower = step.bound(&[(rims[0], true)], true);
    let upper = step.bound(&[(rims[1], false)], false);
    let band = step.face(&[lower, upper], wall, false);
    let near_plane = step.plane([0.0; 3], [0.0, -1.0, 0.0]);
    let near_bound = step.bound(&[(rims[0], false)], true);
    let near = step.face(&[near_bound], near_plane, true);
    let far_plane = step.plane([0.0, height, 0.0], [0.0, 1.0, 0.0]);
    let far_bound = step.bound(&[(rims[1], true)], true);
    let far = step.face(&[far_bound], far_plane, true);
    let view = open_and_preview(
        &step.solid(&[band, near, far], false),
        &PreviewOptions::default(),
    );
    assert_eq!(view.faces.len(), 3, "{:?}", view.faces);
    let band_name = format!("#{band}");
    assert!(view.faces.iter().any(|face| face.face == band_name));
    // Every drawn point of the wall lies between the rims and inside the
    // control pentagon's circumcircle.
    let wall_face = view
        .faces
        .iter()
        .find(|face| face.face == band_name)
        .unwrap();
    for triangle in &view.triangles[wall_face.triangles.clone()] {
        for p in corners(&view, triangle) {
            assert!((-1e-9..=height + 1e-9).contains(&p[1]));
            assert!(p[0].hypot(p[2]) <= 10.0 + 1e-9);
        }
    }
    // Its chords lie inside the convex wall, and no fold adds area.
    let lateral = periodic_cubic_length(&rows[0]) * height;
    let drawn = area(&view, &band_name);
    assert!(
        drawn < lateral && drawn > lateral * 0.95,
        "wall area {drawn}, lateral area {lateral}"
    );
    let expected = periodic_cubic_area(&rows[0]) * height;
    let volume = volume(&view);
    assert!(
        (volume - expected).abs() < expected * 0.03,
        "volume {volume}, expected {expected}"
    );
}

/// A hemisphere written as one rational spline, closed along V, from its rim
/// at U = 0 to a pole at U = 1 that the face declares with a VERTEX_LOOP.
#[test]
fn a_closed_spline_cap_closes_at_its_declared_vertex() {
    let radius = 10.0;
    let s = std::f64::consts::FRAC_1_SQRT_2;
    let mut step = Step::default();
    // Meridian quarter circle as (distance from the axis, height, weight).
    let profile = [(radius, 0.0, 1.0), (radius, radius, s), (0.0, radius, 1.0)];
    let around: [(f64, f64, f64); 9] = [
        (1.0, 0.0, 1.0),
        (1.0, 1.0, s),
        (0.0, 1.0, 1.0),
        (-1.0, 1.0, s),
        (-1.0, 0.0, 1.0),
        (-1.0, -1.0, s),
        (0.0, -1.0, 1.0),
        (1.0, -1.0, s),
        (1.0, 0.0, 1.0),
    ];
    let mut rows = Vec::new();
    let mut weights = Vec::new();
    for &(rho, z, w) in &profile {
        let ids: Vec<usize> = around
            .iter()
            .map(|&(x, y, _)| step.point([rho * x, rho * y, z]))
            .collect();
        rows.push(format!("({})", references(&ids)));
        weights.push(format!(
            "({})",
            around
                .iter()
                .map(|&(_, _, v)| real(w * v))
                .collect::<Vec<_>>()
                .join(",")
        ));
    }
    let dome = step.add(format!(
        "( BOUNDED_SURFACE() B_SPLINE_SURFACE(2,2,({}),.UNSPECIFIED.,.F.,.T.,.F.) B_SPLINE_SURFACE_WITH_KNOTS((3,3),(3,2,2,2,3),(0.,1.),(0.,0.25,0.5,0.75,1.),.UNSPECIFIED.) GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_SURFACE(({})) REPRESENTATION_ITEM('') SURFACE() )",
        rows.join(","),
        weights.join(",")
    ));
    let circle = step.circle([0.0; 3], [0.0, 0.0, 1.0], radius);
    let start = step.vertex([radius, 0.0, 0.0]);
    let rim = step.edge(start, start, circle);
    let pole = step.vertex([0.0, 0.0, radius]);
    let outer = step.bound(&[(rim, true)], true);
    let apex = step.vertex_bound(pole);
    let cap = step.face(&[outer, apex], dome, false);
    let plane = step.plane([0.0; 3], [0.0, 0.0, -1.0]);
    let disk_bound = step.bound(&[(rim, false)], true);
    let disk = step.face(&[disk_bound], plane, true);
    let view = open_and_preview(&step.solid(&[cap, disk], false), &PreviewOptions::default());
    assert_eq!(view.faces.len(), 2, "{:?}", view.faces);
    let cap_name = format!("#{cap}");
    let cap_face = view
        .faces
        .iter()
        .find(|face| face.face == cap_name)
        .unwrap();
    let mut reaches_pole = false;
    for triangle in &view.triangles[cap_face.triangles.clone()] {
        for p in corners(&view, triangle) {
            let r = p[0].hypot(p[1]).hypot(p[2]);
            assert!((r - radius).abs() < 1e-6, "radius {r}");
            assert!(p[2] >= -1e-9);
            reaches_pole |= (p[2] - radius).abs() < 1e-9;
        }
    }
    assert!(reaches_pole);
    // Every drawn point is on the sphere, so the drawing sits inside it.
    let hemisphere = std::f64::consts::TAU / 3.0 * radius.powi(3);
    let volume = volume(&view);
    assert!(
        volume < hemisphere && volume > hemisphere * 0.9,
        "volume {volume}, hemisphere {hemisphere}"
    );
    let surface = std::f64::consts::TAU * radius * radius;
    let drawn = area(&view, &cap_name);
    assert!(drawn < surface && drawn > surface * 0.9, "area {drawn}");
}

/// A cone in a metre file, 89.2 degrees from its axis with a 1 m radius at
/// its placement, cut 3 mm from the axis by a planar disk and closed at a
/// VERTEX_LOOP written to a nanometre near the origin. The placement is
/// 14 mm above the apex, and a meridian sampled one source unit away puts the
/// sampled pole farther off than the rounding of the small coordinates at
/// the apex allows.
#[test]
fn a_flat_metre_cone_closes_at_its_declared_vertex() {
    let (big, angle, rim) = (1.0f64, 1.5567785984f64, 0.003f64);
    let slope = angle.tan();
    let lift = (big / slope * 1e9).round() / 1e9;
    let rim_z = lift + (rim - big) / slope;
    let apex_z = ((lift - big / slope) * 1e9).round() / 1e9;
    let mut step = Step::default();
    let placement = step.placement([0.0, 0.0, lift], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let cone = step.add(format!(
        "CONICAL_SURFACE('',#{placement},{},{})",
        real(big),
        real(angle)
    ));
    let circle = step.circle([0.0, 0.0, rim_z], [0.0, 0.0, 1.0], rim);
    let start = step.vertex([rim, 0.0, rim_z]);
    let edge = step.edge(start, start, circle);
    let pole = step.vertex([0.0, 0.0, apex_z]);
    let outer = step.bound(&[(edge, true)], true);
    let apex = step.vertex_bound(pole);
    let lateral = step.face(&[outer, apex], cone, true);
    let plane = step.plane([0.0, 0.0, rim_z], [0.0, 0.0, 1.0]);
    let disk_bound = step.bound(&[(edge, false)], true);
    let disk = step.face(&[disk_bound], plane, true);
    let import = import(&step.solid(&[lateral, disk], true));
    let view = preview(&import, &PreviewOptions::default());
    assert_eq!(view.faces.len(), 2, "{:?}", view.faces);
    let name = format!("#{lateral}");
    let face = view.faces.iter().find(|face| face.face == name).unwrap();
    let apex_mm = apex_z * 1000.0;
    let mut reaches_apex = false;
    for triangle in &view.triangles[face.triangles.clone()] {
        for p in corners(&view, triangle) {
            assert!(p[0].hypot(p[1]) <= rim * 1000.0 + 1e-9);
            assert!((apex_mm - 1e-6..=rim_z * 1000.0 + 1e-9).contains(&p[2]));
            reaches_apex |= p[0].hypot(p[1]) < 1e-9 && (p[2] - apex_mm).abs() < 1e-9;
        }
    }
    assert!(reaches_apex);
    let cone_volume = std::f64::consts::PI * (rim * 1000.0).powi(2) * (rim / slope * 1000.0) / 3.0;
    let volume = volume(&view);
    assert!(
        (volume - cone_volume).abs() < cone_volume * 0.05,
        "volume {volume}, cone {cone_volume}"
    );
}

/// A plate's circular rim 12.5 mm out, round a plus-shaped hole whose corners
/// stand 0.04 mm inside it. At a coarse display the rim's chords cut the
/// hole's corners although the circle clears them all. Both sides of a
/// two-sided lamina share the rim and the hole.
#[test]
fn a_round_rim_close_to_a_straight_hole_draws_the_plate() {
    let (radius, reach, half) = (12.5, 12.45, 0.5);
    let mut step = Step::default();
    let plane = step.plane([0.0; 3], [0.0, 0.0, 1.0]);
    let circle = step.circle([0.0; 3], [0.0, 0.0, 1.0], radius);
    let start = step.vertex([-radius, 0.0, 0.0]);
    let rim = step.edge(start, start, circle);
    let corners_2d = [
        [-reach, half],
        [-half, half],
        [-half, reach],
        [half, reach],
        [half, half],
        [reach, half],
        [reach, -half],
        [half, -half],
        [half, -reach],
        [-half, -reach],
        [-half, -half],
        [-reach, -half],
    ];
    let hole_vertices: Vec<usize> = corners_2d
        .iter()
        .map(|[x, y]| step.vertex([*x, *y, 0.0]))
        .collect();
    let mut sides = Vec::new();
    for i in 0..corners_2d.len() {
        let j = (i + 1) % corners_2d.len();
        let [a, b] = [corners_2d[i], corners_2d[j]];
        let line = step.line([a[0], a[1], 0.0], [b[0], b[1], 0.0]);
        sides.push((step.edge(hole_vertices[i], hole_vertices[j], line), true));
    }
    let outer = step.bound(&[(rim, true)], true);
    let hole = step.bound(&sides, false);
    let plate = step.face(&[outer, hole], plane, true);
    // Its underside on the same plane closes the shell.
    let back: Vec<(usize, bool)> = sides.iter().rev().map(|&(e, f)| (e, !f)).collect();
    let under_outer = step.bound(&[(rim, false)], true);
    let under_hole = step.bound(&back, false);
    let under = step.face(&[under_outer, under_hole], plane, false);
    let import = import(&step.surfaces(&[plate, under], true));
    // A coarse display: chords of the rim at its default sampling sag 0.24 mm.
    let options = PreviewOptions {
        chord_tolerance: Rational::parse("0.5").unwrap(),
        ..PreviewOptions::default()
    };
    let view = preview(&import, &options);
    assert_eq!(view.faces.len(), 2, "{:?}", view.faces);
    let rim_points: std::collections::BTreeSet<usize> = view
        .edges
        .iter()
        .find(|edge| edge.edge == format!("#{rim}"))
        .unwrap()
        .vertices
        .iter()
        .copied()
        .collect();
    for triangle in &view.triangles {
        let points = corners(&view, triangle);
        for (&index, p) in triangle.vertices.iter().zip(points) {
            let r = p[0].hypot(p[1]);
            assert!(r <= radius + 1e-9);
            // The plate meets the rim only at the rim's own shared samples.
            if r > reach + half {
                assert!(rim_points.contains(&index), "{p:?}");
            }
        }
        let center: P = std::array::from_fn(|i| points.iter().map(|p| p[i]).sum::<f64>() / 3.0);
        let in_hole = (center[0].abs() < reach && center[1].abs() < half)
            || (center[0].abs() < half && center[1].abs() < reach);
        assert!(!in_hole, "triangle inside the hole at {center:?}");
    }
    let hole_area = 2.0 * (2.0 * reach) * (2.0 * half) - (2.0 * half).powi(2);
    let disk = std::f64::consts::PI * radius * radius;
    // Inside the circle, outside the hole, and no worse than the 16-gon.
    let sixteen = 8.0 * radius * radius * (std::f64::consts::TAU / 16.0).sin();
    for side in [plate, under] {
        let drawn = area(&view, &format!("#{side}"));
        assert!(
            drawn <= disk - hole_area + 1e-6 && drawn >= sixteen - hole_area - 1e-6,
            "plate area {drawn}"
        );
    }
}

/// The same closed cap as a polynomial spline: square-cornered rows from a
/// rim, which the face's first row also writes as its edge, to one pole
/// point. Read without its seam the rim's trim had no width in the chart.
#[test]
fn a_closed_polynomial_spline_cap_closes_at_its_declared_vertex() {
    let radius = 10.0;
    let around: [(f64, f64); 9] = [
        (1.0, 0.0),
        (1.0, 1.0),
        (0.0, 1.0),
        (-1.0, 1.0),
        (-1.0, 0.0),
        (-1.0, -1.0),
        (0.0, -1.0),
        (1.0, -1.0),
        (1.0, 0.0),
    ];
    let mut step = Step::default();
    let mut rows = Vec::new();
    let mut rim_controls = Vec::new();
    for (row, (rho, z)) in [(radius, 0.0), (radius, radius), (0.0, radius)]
        .into_iter()
        .enumerate()
    {
        let ids: Vec<usize> = around
            .iter()
            .map(|&(x, y)| step.point([rho * x, rho * y, z]))
            .collect();
        if row == 0 {
            rim_controls = ids.clone();
        }
        rows.push(format!("({})", references(&ids)));
    }
    let dome = step.add(format!(
        "B_SPLINE_SURFACE_WITH_KNOTS('',2,2,({}),.UNSPECIFIED.,.F.,.T.,.F.,(3,3),(3,2,2,2,3),(0.,1.),(0.,0.25,0.5,0.75,1.),.UNSPECIFIED.)",
        rows.join(",")
    ));
    let curve = step.add(format!(
        "B_SPLINE_CURVE_WITH_KNOTS('',2,({}),.UNSPECIFIED.,.T.,.F.,(3,2,2,2,3),(0.,0.25,0.5,0.75,1.),.UNSPECIFIED.)",
        references(&rim_controls)
    ));
    let start = step.vertex([radius, 0.0, 0.0]);
    let rim = step.edge(start, start, curve);
    let pole = step.vertex([0.0, 0.0, radius]);
    let outer = step.bound(&[(rim, true)], true);
    let apex = step.vertex_bound(pole);
    let cap = step.face(&[outer, apex], dome, false);
    let plane = step.plane([0.0; 3], [0.0, 0.0, -1.0]);
    let disk_bound = step.bound(&[(rim, false)], true);
    let disk = step.face(&[disk_bound], plane, true);
    let view = open_and_preview(&step.solid(&[cap, disk], false), &PreviewOptions::default());
    assert_eq!(view.faces.len(), 2, "{:?}", view.faces);
    let cap_name = format!("#{cap}");
    let cap_face = view
        .faces
        .iter()
        .find(|face| face.face == cap_name)
        .unwrap();
    let mut reaches_pole = false;
    for triangle in &view.triangles[cap_face.triangles.clone()] {
        for p in corners(&view, triangle) {
            assert!((-1e-9..=radius + 1e-9).contains(&p[2]));
            assert!(p[0].abs().max(p[1].abs()) <= radius + 1e-9);
            reaches_pole |= p[0].hypot(p[1]) < 1e-9 && (p[2] - radius).abs() < 1e-9;
        }
    }
    assert!(reaches_pole);
    // A closed dome over its own base: more than nothing, less than the box
    // round its control rows.
    let volume = volume(&view);
    let disk_area = area(&view, &format!("#{disk}"));
    assert!(
        volume > disk_area * radius / 4.0 && volume < disk_area * radius,
        "volume {volume} over a base of {disk_area}"
    );
}

/// Whether a mesh is closed with no two neighbours of a face folded together,
/// and how far the middles of its sides and triangles are from a face's
/// surface at most, by the surface's own distance.
fn assert_covered_once(mesh: &PreviewMesh<String, String>, away: &dyn Fn(&str, P) -> f64) -> f64 {
    assert_covered(mesh, 0.0, away)
}

/// [`assert_covered_once`], where a triangle no higher than `low`, the chord target, may lie
/// folded on its neighbour: one between a curved edge's chord and the surface
/// beside it can.
fn assert_covered(
    mesh: &PreviewMesh<String, String>,
    low: f64,
    away: &dyn Fn(&str, P) -> f64,
) -> f64 {
    use std::collections::BTreeMap;
    let mut sides = BTreeMap::<(usize, usize), Vec<usize>>::new();
    let mut farthest = 0.0f64;
    let normals: Vec<P> = mesh
        .triangles
        .iter()
        .enumerate()
        .map(|(i, triangle)| {
            let points = corners(mesh, triangle);
            for (k, a) in triangle.vertices.into_iter().enumerate() {
                sides
                    .entry((a, triangle.vertices[(k + 1) % 3]))
                    .or_default()
                    .push(i);
                let b = points[(k + 1) % 3];
                farthest = farthest.max(away(
                    &triangle.face,
                    std::array::from_fn(|axis| (points[k][axis] + b[axis]) * 0.5),
                ));
            }
            let middle =
                std::array::from_fn(|axis| points.iter().map(|p| p[axis]).sum::<f64>() / 3.0);
            farthest = farthest.max(away(&triangle.face, middle));
            let u: P = std::array::from_fn(|axis| points[1][axis] - points[0][axis]);
            let v: P = std::array::from_fn(|axis| points[2][axis] - points[0][axis]);
            std::array::from_fn(|axis| {
                u[(axis + 1) % 3] * v[(axis + 2) % 3] - u[(axis + 2) % 3] * v[(axis + 1) % 3]
            })
        })
        .collect();
    for ((a, b), run) in &sides {
        let back = sides.get(&(*b, *a)).map_or(0, Vec::len);
        assert_eq!((run.len(), back), (1, 1), "side {a}-{b}");
        let [one, other] = [run[0], sides[&(*b, *a)][0]];
        if mesh.triangles[one].face == mesh.triangles[other].face {
            let facing: f64 = (0..3).map(|i| normals[one][i] * normals[other][i]).sum();
            let height = |i: usize| {
                let [a, b, c] = corners(mesh, &mesh.triangles[i]);
                let side = |a: P, b: P| (a[0] - b[0]).hypot(a[1] - b[1]).hypot(a[2] - b[2]);
                let longest = side(a, b).max(side(b, c)).max(side(c, a));
                normals[i][0].hypot(normals[i][1]).hypot(normals[i][2]) / longest
            };
            assert!(
                facing >= 0.0 || height(one).min(height(other)) <= low,
                "triangles {one} and {other} fold together"
            );
        }
    }
    farthest
}

/// Tapered plugs of odd sizes. Their rims run straight in the wall's chart but
/// for the rounding of their angles, and the hairline triangles between a rim
/// and the chart's edge used to be drawn as part of the wall: chords across
/// the whole plug. The body then fell back to sixteen steps a turn, whatever
/// distance the caller asked for.
#[test]
fn tapered_plugs_are_covered_once_within_the_chord_target() {
    for (low, high, height) in [
        (6.227318_f64, 8.7249_f64, 2.6011_f64),
        (0.7506, 1.9, 1.0),
        (35.271, 38.0127, 1.2),
        (5.537386, 5.0, 11.1033),
        (12.5, 12.5, 7.3),
    ] {
        let mut step = Step::default();
        let taper = ((high - low) / height).atan();
        let wall = {
            let placement = step.placement([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
            step.add(if taper == 0.0 {
                format!("CYLINDRICAL_SURFACE('',#{placement},{})", real(low))
            } else {
                format!(
                    "CONICAL_SURFACE('',#{placement},{},{})",
                    real(low),
                    real(taper)
                )
            })
        };
        let rims = [(low, 0.0), (high, height)].map(|(radius, z)| {
            let circle = step.circle([0.0, 0.0, z], [0.0, 0.0, 1.0], radius);
            // The two rims start at different places round the plug.
            let start = if z == 0.0 {
                [radius, 0.0, z]
            } else {
                [0.0, radius, z]
            };
            let vertex = step.vertex(start);
            step.edge(vertex, vertex, circle)
        });
        let bounds = [
            step.bound(&[(rims[0], true)], true),
            step.bound(&[(rims[1], false)], false),
        ];
        let side = step.face(&bounds, wall, true);
        let below = step.plane([0.0; 3], [0.0, 0.0, -1.0]);
        let below_bound = step.bound(&[(rims[0], false)], true);
        let below = step.face(&[below_bound], below, true);
        let above = step.plane([0.0, 0.0, height], [0.0, 0.0, 1.0]);
        let above_bound = step.bound(&[(rims[1], true)], true);
        let above = step.face(&[above_bound], above, true);
        let import = import(&step.solid(&[side, below, above], false));
        let view = preview(&import, &PreviewOptions::default());
        let name = format!("#{side}");
        let away = |face: &str, p: P| {
            if face == name {
                let radius = low + (high - low) * p[2] / height;
                (p[0].hypot(p[1]) - radius).abs() * taper.cos()
            } else {
                p[2].abs().min((p[2] - height).abs())
            }
        };
        let farthest = assert_covered_once(&view, &away);
        assert!(farthest <= 0.01, "{low} to {high}: {farthest} mm off");
        let expected = std::f64::consts::PI * height * (low * low + low * high + high * high) / 3.0;
        let volume = volume(&view);
        assert!(
            (volume - expected).abs() < expected * 0.03,
            "{low} to {high}: volume {volume}, expected {expected}"
        );
    }
}

/// A fitted body: a square plate with a round bore. It used to be drawn at
/// sixteen steps a turn, 0.019 mm off the bore's wall.
#[test]
fn a_fitted_bore_is_covered_once_within_the_chord_target() {
    use catallax_topology::numerical::{NumericalOptions, build};
    let body = build(
        bore::bore(),
        NumericalOptions::default(),
        &mut Decider::default(),
    )
    .unwrap();
    let view = catallax_mesh::preview_numerical_body(
        &body,
        &PreviewOptions::default(),
        &mut Decider::default(),
    )
    .unwrap();
    let farthest = assert_covered_once(&view, &|_, p| {
        if p[2] > 1e-9 && p[2] < 1.0 - 1e-9 && p[0].abs().max(p[1].abs()) < 1.5 {
            (p[0].hypot(p[1]) - 1.0).abs()
        } else {
            0.0
        }
    });
    assert!(farthest <= 0.01, "{farthest} mm off");
    let expected = 16.0 - std::f64::consts::PI;
    let volume = volume(&view);
    assert!(
        (volume - expected).abs() < 0.04,
        "volume {volume}, expected {expected}"
    );
}

/// A quarter cylinder whose one corner lies 0.015 mm off its edges, which its
/// own tolerance allows. Drawn ten times finer than that, its flat faces were
/// refused: their triangles reach the corner, and cover that much less.
#[test]
fn a_corner_off_its_faces_by_its_tolerance_draws_at_a_finer_chord() {
    use catallax_topology::numerical::{NumericalOptions, admit_import};
    let mut definition = quarter::quarter();
    definition.vertices[0].position[2] = Rational::parse("0.015").unwrap();
    let options = NumericalOptions {
        tolerance_mm: Rational::parse("0.01").unwrap(),
        vertex_tolerance_mm: None,
    };
    let dec = &mut Decider::default();
    let body = admit_import(definition, Vec::new(), options, dec).unwrap();
    let fine = PreviewOptions {
        chord_tolerance: Rational::parse("0.001").unwrap(),
        ..PreviewOptions::default()
    };
    let view = catallax_mesh::preview_numerical_body(&body, &fine, dec).unwrap();
    assert_eq!(view.faces.len(), 5);
    assert_covered_once(&view, &|_, _| 0.0);
    let volume = volume(&view);
    assert!(
        (volume - std::f64::consts::FRAC_PI_4).abs() < 0.01,
        "volume {volume}"
    );
}

/// A ball with a flat pocket, its face bounded by the pocket's rim alone. The
/// rim keeps the face on its left, so the face is everything outside it; it
/// used to be drawn as the cap inside.
#[test]
fn a_ball_with_a_flat_pocket_is_drawn_around_it() {
    let (radius, depth) = (10.0f64, 8.0f64);
    let rim = (radius * radius - depth * depth).sqrt();
    let mut step = Step::default();
    let placement = step.placement([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let sphere = step.add(format!(
        "SPHERICAL_SURFACE('',#{placement},{})",
        real(radius)
    ));
    let normal = [1.0, 0.0, 0.0];
    let center = [depth, 0.0, 0.0];
    let placement = step.placement(center, normal, [0.0, 0.0, 1.0]);
    let circle = step.add(format!("CIRCLE('',#{placement},{})", real(rim)));
    let vertex = step.vertex([depth, 0.0, rim]);
    let edge = step.edge(vertex, vertex, circle);
    let plane = step.add(format!("PLANE('',#{placement})"));
    let pocket_bound = step.bound(&[(edge, true)], true);
    let pocket = step.face(&[pocket_bound], plane, true);
    let ball_bound = step.bound(&[(edge, false)], false);
    let ball = step.face(&[ball_bound], sphere, true);
    let faces = [pocket, ball];
    let source = step.solid(&faces, false);
    let import = tolerant::admission::import_step(
        source.as_bytes(),
        &sha256_hex(source.as_bytes()),
        Default::default(),
        &mut Decider::default(),
    )
    .unwrap();
    let view = preview(&import, &PreviewOptions::default());
    let name = format!("#{ball}");
    let farthest = assert_covered(&view, 0.01, &|face, p| {
        if face == name {
            (p[0].hypot(p[1]).hypot(p[2]) - radius).abs()
        } else {
            (p[0] - depth).abs()
        }
    });
    assert!(farthest <= 0.01, "{farthest} mm off");
    let cap = std::f64::consts::TAU * radius * (radius - depth);
    let expected = 2.0 * std::f64::consts::TAU * radius * radius - cap;
    let drawn = area(&view, &name);
    assert!(
        (drawn - expected).abs() < expected * 0.005,
        "area {drawn}, expected {expected}"
    );
    // The preview read straight from the file draws it the same way.
    let options = PreviewOptions::default();
    let direct = preview_step(source.as_bytes(), &options, &mut Decider::default()).unwrap();
    let drawn = area(&direct.mesh, &name);
    assert!(
        (drawn - expected).abs() < expected * 0.005,
        "area {drawn}, expected {expected}, straight from the file"
    );
}

/// Flat cuts of 20 degrees round given places on a ball or a ring's tube.
fn flat_cut(step: &mut Step, centre: P, out: P, along: P, rim: f64) -> (usize, usize) {
    let vertex = step.vertex(std::array::from_fn(|k| centre[k] + along[k] * rim));
    let circle = step.arc(centre, out, along, rim);
    let edge = step.edge(vertex, vertex, circle);
    let plane = step.plane(centre, out);
    let bound = step.bound(&[(edge, true)], true);
    (step.face(&[bound], plane, true), edge)
}

fn import_unlimited(source: &str) -> tolerant::admission::TolerantImport {
    tolerant::admission::import_step(
        source.as_bytes(),
        &sha256_hex(source.as_bytes()),
        Default::default(),
        &mut Decider::default(),
    )
    .unwrap()
}

/// Balls cut flat in so many places, so close together, that no meridian runs
/// clear of them all. Every boundary of the round face is a hole, and the ball
/// has to be opened along a line that winds between them. It used to be drawn
/// as the holes alone.
#[test]
fn a_ball_with_no_clear_meridian_opens_between_its_holes() {
    let radius = 10.0;
    for (around, rows, degrees) in [(4, [30.0_f64, -30.0], 20.0_f64)] {
        let reach = degrees.to_radians();
        let mut step = Step::default();
        let ball = step.sphere(radius);
        let mut rims = Vec::new();
        let mut faces = Vec::new();
        for (row, latitude) in rows.iter().enumerate() {
            let (up, level) = latitude.to_radians().sin_cos();
            for i in 0..around {
                let turn = (f64::from(i) + 0.5 * row as f64) / f64::from(around);
                let (sin, cos) = (turn * std::f64::consts::TAU).sin_cos();
                let out = [level * cos, level * sin, up];
                let along = [-up * cos, -up * sin, level];
                let centre = out.map(|v| v * radius * reach.cos());
                let (face, edge) = flat_cut(&mut step, centre, out, along, radius * reach.sin());
                faces.push(face);
                rims.push(step.bound(&[(edge, false)], rims.is_empty()));
            }
        }
        let holes = rims.len();
        let round = step.face(&rims, ball, true);
        faces.push(round);
        let import = import_unlimited(&step.solid(&faces, false));
        let view = preview(&import, &PreviewOptions::default());
        assert_eq!(view.faces.len(), holes + 1);
        let name = format!("#{round}");
        assert_covered(&view, 0.01, &|_, _| 0.0);
        let cap = 2.0 / 3.0 - reach.cos() + reach.cos().powi(3) / 3.0;
        let expected = std::f64::consts::PI * radius.powi(3) * (4.0 / 3.0 - holes as f64 * cap);
        let volume = volume(&view);
        assert!(
            (volume - expected).abs() < expected * 0.002,
            "{holes} cuts: volume {volume} of {expected}"
        );
        let cap = std::f64::consts::TAU * radius * radius * (1.0 - reach.cos());
        let expected = 4.0 * std::f64::consts::PI * radius * radius - holes as f64 * cap;
        let drawn = area(&view, &name);
        assert!(
            (drawn - expected).abs() < expected * 0.005,
            "{drawn} of {expected}"
        );
    }
}

/// How far a point is from the sphere of a radius at the origin.
fn off_sphere(p: P, radius: f64) -> f64 {
    (p[0].hypot(p[1]).hypot(p[2]) - radius).abs()
}

/// A ball as two faces that meet along one great circle through both poles.
/// Each face's edges leave a pole half a turn from where they reached it, and
/// the choice between the two ways round used to fall on rounding: both faces
/// were left out, and the ball drew as nothing.
#[test]
fn a_ball_of_two_halves_that_meet_through_the_poles_draws_whole() {
    for radius in [1.0, 10.0, 25.0] {
        let mut step = Step::default();
        let ball = step.sphere(radius);
        let north = step.vertex([0.0, 0.0, radius]);
        let south = step.vertex([0.0, 0.0, -radius]);
        let circle = step.arc([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], radius);
        let up = step.edge(south, north, circle);
        let down = step.edge(north, south, circle);
        let plus = step.bound(&[(up, true), (down, true)], true);
        let minus = step.bound(&[(down, false), (up, false)], true);
        let halves = [
            step.face(&[plus], ball, true),
            step.face(&[minus], ball, true),
        ];
        let view = open_and_preview(&step.solid(&halves, false), &PreviewOptions::default());
        let farthest = assert_covered(&view, 0.01, &|_, p| off_sphere(p, radius));
        assert!(farthest <= 0.01, "{farthest} mm off a ball of {radius} mm");
        let expected = 4.0 / 3.0 * std::f64::consts::PI * radius.powi(3);
        let volume = volume(&view);
        let short = expected - volume;
        assert!(
            (0.0..=0.01 * 4.0 * std::f64::consts::PI * radius * radius).contains(&short),
            "volume {volume} of {expected}"
        );
    }
}

/// Wedges of a ball: one sphere face between two half meridians from pole to
/// pole, closed by two half discs. Narrow or wide, the face is the part its
/// sense flag and its boundary's direction give.
#[test]
fn wedges_of_a_ball_from_pole_to_pole_draw_whole() {
    let radius = 10.0;
    for degrees in [20.0_f64, 90.0, 180.0, 270.0, 340.0] {
        let angle = degrees.to_radians();
        let mut step = Step::default();
        let ball = step.sphere(radius);
        let ends = [[0.0, 0.0, -radius], [0.0, 0.0, radius]];
        let [south, north] = ends.map(|p| step.vertex(p));
        let axis = step.line(ends[0], ends[1]);
        let axis = step.edge(south, north, axis);
        let mut faces = Vec::new();
        let sides = [0.0, angle].map(|at: f64| {
            // The meridian at this longitude, run from the south pole.
            let normal = [at.sin(), -at.cos(), 0.0];
            let circle = step.arc([0.0; 3], normal, [0.0, 0.0, -1.0], radius);
            (step.edge(south, north, circle), normal)
        });
        for (i, (meridian, normal)) in sides.into_iter().enumerate() {
            let first = i == 0;
            let out = if first { normal } else { normal.map(|v| -v) };
            let plane = step.plane([0.0; 3], out);
            let bound = step.bound(&[(meridian, first), (axis, !first)], true);
            faces.push(step.face(&[bound], plane, true));
        }
        let bound = step.bound(&[(sides[1].0, true), (sides[0].0, false)], true);
        let round = step.face(&[bound], ball, true);
        faces.push(round);
        let import = import(&step.solid(&faces, false));
        let view = preview(&import, &PreviewOptions::default());
        assert_eq!(view.faces.len(), 3, "a wedge of {degrees} degrees");
        let name = format!("#{round}");
        assert_covered(&view, 0.01, &|_, _| 0.0);
        let sphere = view
            .triangles
            .iter()
            .filter(|triangle| triangle.face == name);
        let farthest = sphere
            .flat_map(|triangle| corners(&view, triangle))
            .map(|p| off_sphere(p, radius))
            .fold(0.0, f64::max);
        assert!(farthest <= 0.01, "{farthest}");
        let expected = 2.0 / 3.0 * angle * radius.powi(3);
        let volume = volume(&view);
        assert!(
            (volume - expected).abs() <= 0.01 * 2.0 * angle * radius * radius + 0.01,
            "a wedge of {degrees} degrees: volume {volume} of {expected}"
        );
    }
}

/// The one body of a file, drawn by both routes that read one.
fn both_routes(source: &str, options: &PreviewOptions) -> [PreviewMesh<String, String>; 2] {
    let dec = &mut Decider::default();
    let direct = preview_step(source.as_bytes(), options, dec);
    let import = import_unlimited(source);
    let views = [
        preview(&import, options),
        direct.unwrap_or_else(|reason| panic!("{reason:?}")).mesh,
    ];
    for view in &views {
        assert!(view.omitted.is_empty(), "{:?}", view.omitted);
        assert_covered(view, 1.0, &|_, _| 0.0);
    }
    views
}

/// A cap of a ball whose round face carries the wrong sense flag. Its boundary
/// is then the boundary of the rest of the ball, which used to be drawn: a
/// closed picture 1,130 mm2 in area where the cap has 126, inside out. Only the
/// cap whose rim is a hole of the ball's chart was put right, by one route.
#[test]
fn a_cap_with_the_wrong_sense_flag_draws_as_the_cap() {
    for out in [[0.0, 0.0, 1.0], [0.0, 0.0, -1.0], [1.0, 0.0, 0.0]] {
        for flag in [true, false] {
            let mut step = Step::default();
            let ball = step.sphere(10.0);
            let along = [0.0, 1.0, 0.0];
            let centre = out.map(|v| v * 8.0);
            let circle = step.arc(centre, out, along, 6.0);
            let vertex = step.vertex([centre[0], 6.0, centre[2]]);
            let edge = step.edge(vertex, vertex, circle);
            let plane = step.plane(centre, out);
            let bound = step.bound(&[(edge, true)], true);
            let dome = step.face(&[bound], ball, flag);
            let bound = step.bound(&[(edge, false)], true);
            let disk = step.face(&[bound], plane, false);
            let source = step.solid(&[dome, disk], false);
            for view in both_routes(&source, &PreviewOptions::default()) {
                let expected = std::f64::consts::PI * 4.0 * 28.0 / 3.0;
                let volume = volume(&view);
                assert!(
                    (volume - expected).abs() < 1.0,
                    "{out:?} flag {flag}: {volume} of {expected}"
                );
                let dome = area(&view, &format!("#{dome}"));
                assert!(
                    (dome - 40.0 * std::f64::consts::PI).abs() < 0.5,
                    "{out:?} flag {flag}: {dome}"
                );
            }
        }
    }
}

/// A square block with a dome of a ball on it, whose round face carries the
/// wrong sense flag. Read as written, the file has a round pocket in place of
/// the dome. In a thick block that is a part, and the one the file describes.
/// In a thin one the pocket breaks through the bottom, though the shell still
/// holds more than nothing: the flag is wrong, and the dome is drawn.
#[test]
fn a_dome_or_the_pocket_its_flag_describes_is_whichever_makes_a_solid() {
    let (radius, rim, half) = (10.0f64, 8.0f64, 15.0f64);
    // The ball's centre lies 6 mm below the top, so the pocket is 16 mm deep.
    let sink = (radius * radius - rim * rim).sqrt();
    let dome = std::f64::consts::PI * (radius - sink).powi(2) * (2.0 * radius + sink) / 3.0;
    let ball = 4.0 / 3.0 * std::f64::consts::PI * radius.powi(3);
    for (depth, flag, expected) in [
        (20.0f64, true, dome),
        (20.0, false, dome - ball),
        (12.0, true, dome),
        (12.0, false, dome),
    ] {
        let expected = 4.0 * half * half * depth + expected;
        let mut step = Step::default();
        let corners: Vec<P> = [-depth, 0.0]
            .into_iter()
            .flat_map(|z| {
                [[-half, -half], [half, -half], [half, half], [-half, half]].map(|[x, y]| [x, y, z])
            })
            .collect();
        let vertices: Vec<usize> = corners.iter().map(|p| step.vertex(*p)).collect();
        let mut edges = std::collections::BTreeMap::new();
        let mut faces = Vec::new();
        for (ring, normal) in [
            ([0, 3, 2, 1], [0.0, 0.0, -1.0]),
            ([0, 1, 5, 4], [0.0, -1.0, 0.0]),
            ([1, 2, 6, 5], [1.0, 0.0, 0.0]),
            ([2, 3, 7, 6], [0.0, 1.0, 0.0]),
            ([3, 0, 4, 7], [-1.0, 0.0, 0.0]),
            ([4, 5, 6, 7], [0.0, 0.0, 1.0]),
        ] {
            let uses: Vec<_> = (0..4)
                .map(|i| {
                    let [a, b] = [ring[i], ring[(i + 1) % 4]];
                    let edge = *edges.entry([a.min(b), a.max(b)]).or_insert_with(|| {
                        let line = step.line(corners[a.min(b)], corners[a.max(b)]);
                        step.edge(vertices[a.min(b)], vertices[a.max(b)], line)
                    });
                    (edge, a < b)
                })
                .collect();
            let bound = step.bound(&uses, true);
            let plane = step.plane(corners[ring[0]], normal);
            faces.push((bound, plane));
        }
        let circle = step.circle([0.0; 3], [0.0, 0.0, 1.0], rim);
        let start = step.vertex([rim, 0.0, 0.0]);
        let edge = step.edge(start, start, circle);
        let hole = step.bound(&[(edge, false)], false);
        let mut faces: Vec<usize> = faces
            .into_iter()
            .enumerate()
            .map(|(i, (bound, plane))| {
                let bounds = if i == 5 {
                    vec![bound, hole]
                } else {
                    vec![bound]
                };
                step.face(&bounds, plane, true)
            })
            .collect();
        let placement = step.placement([0.0, 0.0, -sink], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let surface = step.add(format!(
            "SPHERICAL_SURFACE('',#{placement},{})",
            real(radius)
        ));
        let bound = step.bound(&[(edge, true)], true);
        faces.push(step.face(&[bound], surface, flag));
        for view in both_routes(&step.solid(&faces, false), &PreviewOptions::default()) {
            let volume = volume(&view);
            assert!(
                (volume - expected).abs() < 10.0,
                "{depth} mm deep, flag {flag}: {volume} of {expected}"
            );
        }
    }
}

/// Thin tubes with one end cut aslant, no wider than the chord target, whole and
/// with a hole through one wall. The slanted rim's highest point used to pass
/// for a pole, because the tube is as thin there as the target, and the side was
/// left out of the picture.
#[test]
fn a_tube_thinner_than_the_chord_target_keeps_its_side() {
    for (radius, chord) in [
        (0.004f64, "0.01"),
        (0.1, "0.25"),
        (0.3, "0.64"),
        (0.02, "0.64"),
    ] {
        for slope in [0.0f64, 0.001, 0.3, 1.0, 3.0] {
            for hole in [false, true] {
                let top = radius * 12.0;
                let mut step = Step::default();
                let placement = step.placement([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
                let tube = step.add(format!(
                    "CYLINDRICAL_SURFACE('',#{placement},{})",
                    real(radius)
                ));
                let circle = step.circle([0.0; 3], [0.0, 0.0, 1.0], radius);
                let start = step.vertex([radius, 0.0, 0.0]);
                let low = step.edge(start, start, circle);
                // The slanted plane through the axis at the top.
                let long = 1.0f64.hypot(slope);
                let (out, along) = (
                    [-slope / long, 0.0, 1.0 / long],
                    [1.0 / long, 0.0, slope / long],
                );
                let place = step.placement([0.0, 0.0, top], out, along);
                let ellipse = step.add(format!(
                    "ELLIPSE('',#{place},{},{})",
                    real(radius * long),
                    real(radius)
                ));
                let start = step.vertex([radius, 0.0, top + slope * radius]);
                let high = step.edge(start, start, ellipse);
                let mut bounds = vec![
                    step.bound(&[(low, true)], true),
                    step.bound(&[(high, false)], false),
                ];
                let mut faces = Vec::new();
                if hole {
                    // A square window, a quarter turn wide, with a floor of its
                    // own shape a little way in, so the solid stays closed.
                    let (from, to) = (radius * 2.0, radius * 4.0);
                    let turn = std::f64::consts::FRAC_PI_4;
                    let at = |angle: f64, z: f64| [radius * angle.cos(), radius * angle.sin(), z];
                    let corners = [at(-turn, from), at(turn, from), at(turn, to), at(-turn, to)];
                    let ids = corners.map(|p| step.vertex(p));
                    let edges: Vec<usize> = (0..4)
                        .map(|i| {
                            let [a, b] = [corners[i], corners[(i + 1) % 4]];
                            let curve = if i % 2 == 1 {
                                step.line(a, b)
                            } else {
                                let up = if i == 0 { 1.0 } else { -1.0 };
                                step.circle([0.0, 0.0, a[2]], [0.0, 0.0, up], radius)
                            };
                            step.edge(ids[i], ids[(i + 1) % 4], curve)
                        })
                        .collect();
                    let back: Vec<_> = edges.iter().rev().map(|edge| (*edge, false)).collect();
                    bounds.push(step.bound(&back, false));
                    // Flat floor and two flat sides: the window's chord plane.
                    let chord = [ids[0], ids[1], ids[2], ids[3]];
                    let depth = radius * turn.cos();
                    let rungs = [
                        step.line(corners[0], corners[1]),
                        step.line(corners[3], corners[2]),
                    ];
                    let rungs = [
                        step.edge(chord[0], chord[1], rungs[0]),
                        step.edge(chord[3], chord[2], rungs[1]),
                    ];
                    let floor = step.plane([depth, 0.0, from], [1.0, 0.0, 0.0]);
                    let bound = step.bound(
                        &[
                            (rungs[0], true),
                            (edges[1], true),
                            (rungs[1], false),
                            (edges[3], true),
                        ],
                        true,
                    );
                    faces.push(step.face(&[bound], floor, true));
                    let lower = step.plane([0.0, 0.0, from], [0.0, 0.0, 1.0]);
                    let bound = step.bound(&[(edges[0], true), (rungs[0], false)], true);
                    faces.push(step.face(&[bound], lower, true));
                    let upper = step.plane([0.0, 0.0, to], [0.0, 0.0, -1.0]);
                    let bound = step.bound(&[(edges[2], true), (rungs[1], true)], true);
                    faces.push(step.face(&[bound], upper, true));
                }
                let side = step.face(&bounds, tube, true);
                let below = step.plane([0.0; 3], [0.0, 0.0, -1.0]);
                let bound = step.bound(&[(low, false)], true);
                faces.push(step.face(&[bound], below, true));
                let above = step.plane([0.0, 0.0, top], out);
                let bound = step.bound(&[(high, true)], true);
                faces.push(step.face(&[bound], above, true));
                faces.push(side);
                let options = PreviewOptions {
                    chord_tolerance: Rational::parse(chord).unwrap(),
                    ..PreviewOptions::default()
                };
                let count = faces.len();
                let segment = radius * radius * (std::f64::consts::FRAC_PI_4 - 0.5);
                let whole = std::f64::consts::PI * radius * radius * top;
                let expected = whole - if hole { segment * radius * 2.0 } else { 0.0 };
                for view in both_routes(&step.solid(&faces, false), &options) {
                    assert_eq!(view.faces.len(), count);
                    // Its rims are drawn as squares at the least.
                    let volume = volume(&view);
                    assert!(
                        (0.55..1.01).contains(&(volume / expected)),
                        "radius {radius} at {chord}, slope {slope}, hole {hole}: {volume} of {expected}"
                    );
                }
            }
        }
    }
}

/// Tubes with windows staggered so that no straight cut from end to end misses
/// them, few round and many high. The way between them winds round further than
/// one turn, which is where it used to run into windows nobody had laid out.
#[test]
fn a_tall_tube_with_staggered_windows_opens() {
    let (radius, height) = (50.0f64, 100.0f64);
    for (rows, around) in [(3usize, 6usize), (20, 8), (50, 8), (40, 3)] {
        let mut step = Step::default();
        let placement = step.placement([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let tube = step.add(format!(
            "CYLINDRICAL_SURFACE('',#{placement},{})",
            real(radius)
        ));
        let rims = [0.0, height].map(|z| {
            let circle = step.circle([0.0, 0.0, z], [0.0, 0.0, 1.0], radius);
            let start = step.vertex([radius, 0.0, z]);
            step.edge(start, start, circle)
        });
        let mut bounds = vec![
            step.bound(&[(rims[0], true)], true),
            step.bound(&[(rims[1], false)], false),
        ];
        let pitch = height / rows as f64;
        let wide = std::f64::consts::TAU / around as f64;
        for row in 0..rows {
            for i in 0..around {
                let middle = (i as f64 + 0.5 * (row % 2) as f64) * wide;
                let z = (row as f64 + 0.5) * pitch;
                let (from, to) = (z - pitch * 0.3, z + pitch * 0.3);
                let [left, right] = [middle - wide * 0.35, middle + wide * 0.35];
                let at = |angle: f64, z: f64| [radius * angle.cos(), radius * angle.sin(), z];
                let corners = [at(left, from), at(left, to), at(right, to), at(right, from)];
                let ids = corners.map(|p| step.vertex(p));
                let uses: Vec<_> = (0..4)
                    .map(|i| {
                        let [a, b] = [corners[i], corners[(i + 1) % 4]];
                        let curve = if i % 2 == 0 {
                            step.line(a, b)
                        } else {
                            let up = if i == 1 { 1.0 } else { -1.0 };
                            step.circle([0.0, 0.0, a[2]], [0.0, 0.0, up], radius)
                        };
                        (step.edge(ids[i], ids[(i + 1) % 4], curve), true)
                    })
                    .collect();
                bounds.push(step.bound(&uses, false));
            }
        }
        let side = step.face(&bounds, tube, true);
        let source = step.solid(&[side], false);
        let options = PreviewOptions::default();
        let (view, work) = with_operation_budget(100_000_000, || {
            preview_step(source.as_bytes(), &options, &mut Decider::default())
        });
        assert!(!work.exhausted);
        let view = view.unwrap_or_else(|reason| panic!("{rows} by {around}: {reason:?}"));
        let whole = std::f64::consts::TAU * radius * height;
        let expected = whole * (1.0 - 0.7 * 0.6);
        let drawn = area(&view.mesh, &format!("#{side}"));
        assert!(
            (drawn - expected).abs() < expected * 0.001,
            "{rows} by {around}: {drawn} of {expected}"
        );
    }
}
