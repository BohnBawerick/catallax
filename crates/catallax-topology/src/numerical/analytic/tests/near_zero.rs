//! The research list of near-zero sign decisions for finite loops. Each
//! fixture takes its answer from an independent oracle, never from the
//! proof's own arithmetic: a polynomial sign, exact contact, an affine image
//! of a decided fixture, or a crossing placed by construction.
use super::*;
use catallax_numbers::Real;
use catallax_shapes::{Line, Plane, Point3, RPoint3, RVector3, Vector3};

type Uv = [Rational; 2];

const INSIDE: &str = "hole is not strictly inside the outer loop";
const CROSSES: &str = "hole crosses or touches another boundary";
const OVERLAP: &str = "interior holes overlap or nest";

fn pow2(k: i64) -> Rational {
    Rational::one().mul_pow2(k)
}

/// The tolerance the parent's strict-gap fixture records.
fn recorded() -> Rational {
    pow2(-180)
}

fn unit() -> Uv {
    [q("9999/10001"), q("200/10001")]
}

/// `pi * n / d`, rounded at 1,024 bits.
fn angle(n: i64, d: i64) -> Rational {
    &Ball::pi(1024).mid() * &Rational::from_ratio(n, d).unwrap()
}

/// The point of the circle about `center` of radius `r` at angle `t`, rounded.
fn on_circle(center: &Uv, r: &Rational, t: &Rational) -> Uv {
    let t = Ball::from_rational(t, 1024);
    [
        &center[0] + &(r * &t.cos().mid()),
        &center[1] + &(r * &t.sin().mid()),
    ]
}

// The oracle of the strict-gap fixture: the inner radius's fourth power is
// 5001/5000, so a near end at distance `d` lies outside the inner circle
// exactly when 5000 d^4 > 5001.
fn outside_oracle(d: &Rational) -> bool {
    let square = d * d;
    (Rational::from_i64(5000) * (&square * &square) - Rational::from_i64(5001)).sign()
        == Sign::Positive
}

/// The parent's strict-gap fixture with the gap `2^-k`: the near end of the
/// half-disk is that far outside or inside the inner arc of radius
/// `1.0002^(1/4)`, from an enclosure of the radius at `k + 64` bits.
fn strict_gap(k: i64, outside: bool) -> NumericalDefinition {
    let radius_sq = Real::from(q("1.0002")).sqrt();
    let bits = u32::try_from(k + 64).unwrap().max(512);
    let fine = Decider::default()
        .enclose_at(&radius_sq, bits)
        .unwrap()
        .sqrt()
        .unwrap();
    let distance = if outside {
        &fine.hi() + &pow2(-k)
    } else {
        &fine.lo() - &pow2(-k)
    };
    assert_eq!(outside_oracle(&distance), outside);
    radial_half_disk(distance, radius_sq, fine.mid(), q("0.0002"), unit())
}

fn admit(def: NumericalDefinition, tolerance: &Rational) -> Result<(), Refusal> {
    let options = NumericalOptions {
        tolerance_mm: tolerance.clone(),
        ..NumericalOptions::default()
    };
    admit_recorded(
        BodyKind::Surface,
        def,
        Vec::new(),
        options,
        tolerance,
        &mut Decider::default(),
    )
    .map(drop)
}

/// Admits under the default allowance and checks that it was enough and that
/// no proof work came back as a refund.
fn admit_fully(def: NumericalDefinition, tolerance: &Rational) -> Result<(), Refusal> {
    let (answer, work) = with_operation_budget(DEFAULT_WORK, || admit(def, tolerance));
    assert!(!work.exhausted, "{work:?}");
    assert_eq!(work.refunded, 0, "{work:?}");
    answer
}

/// An admission when `valid`, otherwise an invalid trim with one of `messages`.
fn decided(answer: Result<(), Refusal>, valid: bool, messages: &[&str]) {
    match answer {
        Ok(()) => assert!(valid, "an invalid face was admitted"),
        Err(error) => {
            assert!(!valid, "a valid face was refused: {error:?}");
            assert_eq!(error.code, "numerical.invalid-trim", "{error:?}");
            assert!(
                messages
                    .iter()
                    .any(|message| error.detail.contains(message)),
                "{error:?}"
            );
        }
    }
}

#[test]
fn strict_gaps_from_2_to_the_minus_128_to_2_to_the_minus_4096_are_decided_both_ways() {
    for k in [128, 160, 256, 512, 1024, 4096] {
        for outside in [false, true] {
            let def = strict_gap(k, outside);
            decided(admit_fully(def.clone(), &recorded()), outside, &[INSIDE]);
            // Measured admission refuses the overlap with the same proof. The
            // disjoint face is refused before it by rule T5: its gap is far
            // below the tolerances measured for the vertex and the arc.
            let (answer, work) = with_operation_budget(DEFAULT_WORK, || {
                crate::numerical::build_surface(
                    def,
                    NumericalOptions::default(),
                    &mut Decider::default(),
                )
                .map(drop)
            });
            assert!(!work.exhausted, "2^-{k}: {work:?}");
            if outside {
                assert_eq!(answer.unwrap_err().code, "numerical.tolerance-pair");
            } else {
                decided(answer, false, &[INSIDE]);
            }
        }
    }
}

#[test]
fn a_hole_touching_the_inner_arc_exactly_is_refused() {
    // Unit inner radius and the near end exactly on it: the hole's diameter
    // and its arc both touch the inner arc at that point.
    let def = radial_half_disk(q("1"), q("1").into(), q("1"), q("0.0002"), unit());
    decided(admit_fully(def, &recorded()), false, &[CROSSES, INSIDE]);
}

#[test]
fn the_recorded_tolerance_neither_widens_nor_narrows_the_decision() {
    // Main let a declared end move within a disk of twice the recorded
    // tolerance. The proof reads the curves themselves: gaps just inside,
    // at and just past that radius are decided by the side they are on.
    let tolerance = pow2(-40);
    let disk = tolerance.mul_pow2(1);
    for offset in [&disk - &pow2(-90), disk.clone(), &disk + &pow2(-90)] {
        for outside in [false, true] {
            let distance = if outside {
                &q("1") + &offset
            } else {
                &q("1") - &offset
            };
            let def = radial_half_disk(distance, q("1").into(), q("1"), q("0.0002"), unit());
            decided(admit_fully(def, &tolerance), outside, &[INSIDE]);
        }
    }
}

/// A planar face in z = 0 drawn as closed boundaries of lines and arcs.
#[derive(Default)]
struct Sketch {
    vertices: Vec<NumericalVertex>,
    edges: Vec<NumericalEdge>,
    loops: Vec<Vec<NumericalTrim>>,
}

/// A boundary piece ending at `to`.
enum Piece {
    Line { to: Uv },
    Arc(Box<Arc>),
}

/// An arc's circle has its reference direction `reference`, and its normal
/// is +z when `counterclockwise`.
struct Arc {
    center: Uv,
    radius_sq: Real,
    reference: Uv,
    counterclockwise: bool,
    parameters: [Rational; 2],
    to: Uv,
}

fn line(to: Uv) -> Piece {
    Piece::Line { to }
}

/// An arc about `center` from angle `from` to angle `to_angle`, ending at `to`.
fn arc(center: Uv, radius_sq: Real, from: Rational, to_angle: Rational, to: Uv) -> Piece {
    Piece::Arc(Box::new(Arc {
        center,
        radius_sq,
        reference: [q("1"), q("0")],
        counterclockwise: true,
        parameters: [from, to_angle],
        to,
    }))
}

fn point(uv: &Uv) -> Point3 {
    RPoint3::new(uv[0].clone(), uv[1].clone(), q("0")).to_real()
}

fn vector(x: Rational, y: Rational, z: Rational) -> Vector3 {
    RVector3::new(x, y, z).to_real()
}

impl Sketch {
    fn vertex(&mut self, uv: &Uv) -> usize {
        if let Some(index) = self
            .vertices
            .iter()
            .position(|v| v.position[0] == uv[0] && v.position[1] == uv[1])
        {
            return index;
        }
        self.vertices.push(NumericalVertex {
            key: format!("v{}", self.vertices.len()),
            position: [uv[0].clone(), uv[1].clone(), q("0")],
        });
        self.vertices.len() - 1
    }

    fn boundary(&mut self, start: Uv, pieces: Vec<Piece>) -> &mut Self {
        let mut from = start;
        let mut trims = Vec::new();
        for piece in pieces {
            let (curve, parameters, to) = match piece {
                Piece::Line { to } => (
                    Curve::Line(Line {
                        origin: point(&from),
                        dir: vector(&to[0] - &from[0], &to[1] - &from[1], q("0")),
                    }),
                    [q("0"), q("1")],
                    to,
                ),
                Piece::Arc(arc) => {
                    let Arc {
                        center,
                        radius_sq,
                        reference,
                        counterclockwise,
                        parameters,
                        to,
                    } = *arc;
                    (
                        Curve::Circle(Circle {
                            center: point(&center),
                            normal: vector(
                                q("0"),
                                q("0"),
                                q(if counterclockwise { "1" } else { "-1" }),
                            ),
                            radius_sq,
                            ref_dir: vector(reference[0].clone(), reference[1].clone(), q("0")),
                        }),
                        parameters,
                        to,
                    )
                }
            };
            let vertices = [self.vertex(&from), self.vertex(&to)];
            self.edges.push(NumericalEdge {
                key: format!("e{}", self.edges.len()),
                curve,
                parameters,
                vertices,
            });
            trims.push(NumericalTrim {
                tag: CopyTag::Independent,
                edge: self.edges.len() - 1,
                sense: Sense::Same,
                uv: [from, to.clone()],
            });
            from = to;
        }
        self.loops.push(trims);
        self
    }

    fn face(&self) -> NumericalDefinition {
        NumericalDefinition {
            name: "sketch".into(),
            vertices: self.vertices.clone(),
            edges: self.edges.clone(),
            faces: vec![NumericalFace {
                key: "sketch".into(),
                surface: Surface::Plane(Plane {
                    origin: point(&[q("0"), q("0")]),
                    normal: vector(q("0"), q("0"), q("1")),
                    ref_dir: vector(q("1"), q("0"), q("0")),
                }),
                sense: Sense::Same,
                loops: self.loops.clone(),
            }],
        }
    }
}

fn uv(x: &str, y: &str) -> Uv {
    [q(x), q(y)]
}

/// A counterclockwise square of half-size `half` about `center`, or a
/// clockwise one for a hole.
fn square(sketch: &mut Sketch, center: &Uv, half: &str, counterclockwise: bool) {
    let h = q(half);
    let corner = |sx: i64, sy: i64| {
        [
            &center[0] + &(&h * &Rational::from_i64(sx)),
            &center[1] + &(&h * &Rational::from_i64(sy)),
        ]
    };
    let mut corners = [corner(-1, -1), corner(1, -1), corner(1, 1), corner(-1, 1)];
    if !counterclockwise {
        corners.reverse();
    }
    let start = corners[0].clone();
    let pieces = corners[1..]
        .iter()
        .chain([&start])
        .map(|c| line(c.clone()))
        .collect();
    sketch.boundary(start, pieces);
}

/// The right half of the circle of squared radius `radius_sq` about the
/// origin, clockwise, with its diameter; `h` rounds the radius.
fn right_half_disk(sketch: &mut Sketch, radius_sq: Real, h: &Rational) {
    let top = [q("0"), h.clone()];
    let bottom = [q("0"), -h];
    sketch.boundary(
        top.clone(),
        vec![
            arc(uv("0", "0"), radius_sq, angle(1, 2), angle(-1, 2), bottom),
            line(top),
        ],
    );
}

#[test]
fn a_hole_across_the_complementary_arc_of_another_is_apart_from_it() {
    // The small square crosses the unit circle at (-1, 0), on the half the
    // other hole's arc leaves out. At (1, 0) it crosses the arc itself.
    for (x, valid) in [("-1", true), ("1", false)] {
        let mut sketch = Sketch::default();
        square(&mut sketch, &uv("0", "0"), "3", true);
        right_half_disk(&mut sketch, q("1").into(), &q("1"));
        square(&mut sketch, &uv(x, "0"), "0.1", false);
        let mut def = sketch.face();
        for _ in 0..2 {
            if valid {
                polygon_check(&def.faces[0], &def.edges).unwrap();
            }
            decided(
                admit_fully(def.clone(), &recorded()),
                valid,
                &[CROSSES, OVERLAP],
            );
            def.faces[0].loops.swap(1, 2);
        }
    }
}

#[test]
fn a_strict_gap_between_two_holes_is_decided_in_either_order() {
    // The half-disk's near end is 2^-160 outside or inside the other hole,
    // the right half of the circle of radius 1.0002^(1/4).
    let radius_sq = Real::from(q("1.0002")).sqrt();
    let fine = Decider::default()
        .enclose_at(&radius_sq, 512)
        .unwrap()
        .sqrt()
        .unwrap();
    for outside in [false, true] {
        let distance = if outside {
            &fine.hi() + &pow2(-160)
        } else {
            &fine.lo() - &pow2(-160)
        };
        assert_eq!(outside_oracle(&distance), outside);
        let mut sketch = Sketch::default();
        square(&mut sketch, &uv("0", "0"), "3", true);
        right_half_disk(&mut sketch, radius_sq.clone(), &fine.mid());
        // A clockwise half-disk of radius 0.0002 from its near end, over
        // the left of the direction u, to its far end and back.
        let u = unit();
        let r = q("0.0002");
        let along = |d: &Rational| u.each_ref().map(|c| c * d);
        let near = along(&distance);
        let far = along(&(&distance + &r.mul_pow2(1)));
        let reverse = u.each_ref().map(|c| -c);
        sketch.boundary(
            near.clone(),
            vec![
                Piece::Arc(Box::new(Arc {
                    center: along(&(&distance + &r)),
                    radius_sq: (&r * &r).into(),
                    reference: reverse,
                    counterclockwise: false,
                    parameters: [q("0"), angle(1, 1)],
                    to: far,
                })),
                line(near),
            ],
        );
        let mut def = sketch.face();
        for _ in 0..2 {
            decided(
                admit_fully(def.clone(), &recorded()),
                outside,
                &[CROSSES, OVERLAP],
            );
            def.faces[0].loops.swap(1, 2);
        }
    }
}

/// A rectangle whose right side is at `right`, with a hole: a clockwise unit
/// arc from 9/16 to -7/16 of a half turn, closed by four axis lines. The
/// arc's eighth-span samples straddle its rightmost point.
fn notched(right: &str) -> NumericalDefinition {
    let mut sketch = Sketch::default();
    let corners = [
        uv("-2", "-2"),
        uv(right, "-2"),
        uv(right, "2"),
        uv("-2", "2"),
    ];
    sketch.boundary(
        corners[0].clone(),
        corners[1..]
            .iter()
            .chain([&corners[0]])
            .map(|c| line(c.clone()))
            .collect(),
    );
    let (start, end) = (angle(9, 16), angle(-7, 16));
    let origin = uv("0", "0");
    let first = on_circle(&origin, &q("1"), &start);
    let last = on_circle(&origin, &q("1"), &end);
    let below = [last[0].clone(), q("-1.2")];
    let across = [q("-0.5"), first[1].clone()];
    sketch.boundary(
        first.clone(),
        vec![
            arc(origin, q("1").into(), start, end, last),
            line(below),
            line(uv("-0.5", "-1.2")),
            line(across),
            line(first),
        ],
    );
    sketch.face()
}

#[test]
fn a_crossing_between_polygon_samples_is_found() {
    // At x = 0.99 the unit arc passes the right side between its samples at
    // plus and minus a sixteenth of a turn, where it reaches x = 1. Every
    // sample stays left of the side, so the polygons do not cross.
    let crossing = notched("0.99");
    polygon_check(&crossing.faces[0], &crossing.edges).unwrap();
    decided(admit_fully(crossing, &recorded()), false, &[CROSSES]);
    decided(admit_fully(notched("1.01"), &recorded()), true, &[]);
}

#[test]
fn huge_arc_parameters_do_not_change_either_answer() {
    // 2^40 turns ahead, a 128-bit angle keeps about 85 bits after the point.
    let shift = Ball::pi(1024).mid().mul_pow2(41);
    for outside in [false, true] {
        let mut def = strict_gap(160, outside);
        for edge in &mut def.edges {
            if matches!(edge.curve, Curve::Circle(_)) {
                edge.parameters = edge.parameters.each_ref().map(|t| t + &shift);
            }
        }
        decided(admit_fully(def, &recorded()), outside, &[INSIDE]);
    }
}

/// The definition turned about the x axis by the angle with cosine 3/5.
/// The face's chart turns with it, so every declared UV end is unchanged.
fn tilted(mut def: NumericalDefinition) -> NumericalDefinition {
    let (c, s) = (q("3/5"), q("4/5"));
    let (cr, sr) = (Real::from(c.clone()), Real::from(s.clone()));
    let turn = |y: &mut Real, z: &mut Real| {
        let (y0, z0) = (y.clone(), z.clone());
        *y = &(&cr * &y0) - &(&sr * &z0);
        *z = &(&sr * &y0) + &(&cr * &z0);
    };
    for vertex in &mut def.vertices {
        let [_, y, z] = &vertex.position;
        let (y0, z0) = (y.clone(), z.clone());
        vertex.position[1] = &(&c * &y0) - &(&s * &z0);
        vertex.position[2] = &(&s * &y0) + &(&c * &z0);
    }
    for edge in &mut def.edges {
        match &mut edge.curve {
            Curve::Circle(circle) => {
                turn(&mut circle.center.y, &mut circle.center.z);
                turn(&mut circle.normal.y, &mut circle.normal.z);
                turn(&mut circle.ref_dir.y, &mut circle.ref_dir.z);
            }
            Curve::Line(line) => {
                turn(&mut line.origin.y, &mut line.origin.z);
                turn(&mut line.dir.y, &mut line.dir.z);
            }
            _ => unreachable!(),
        }
    }
    for face in &mut def.faces {
        let Surface::Plane(plane) = &mut face.surface else {
            unreachable!()
        };
        turn(&mut plane.origin.y, &mut plane.origin.z);
        turn(&mut plane.normal.y, &mut plane.normal.z);
        turn(&mut plane.ref_dir.y, &mut plane.ref_dir.z);
    }
    def
}

#[test]
fn a_tilted_face_keeps_both_answers() {
    for outside in [false, true] {
        let def = tilted(strict_gap(160, outside));
        decided(admit_fully(def, &recorded()), outside, &[INSIDE]);
    }
}

#[test]
fn nearly_edge_on_holes_keep_their_nesting_in_either_order() {
    // The parent's tilted holes, turned almost edge-on: each projects to
    // 2000/1000001 of its height, an affine image that keeps nesting.
    let tolerance = q("0.0005");
    let scale = q("2000/1000001");
    for (distance, nested) in [(q("1.0025"), true), (q("0.991"), false)] {
        let NumericalDefinition {
            mut faces,
            mut edges,
            ..
        } = half_annulus(
            [&distance * &q("99/101"), &distance * &q("20/101")],
            &q("0.001"),
        );
        let face = &mut faces[0];
        half_disk(face, &mut edges, 2);
        for edge in &mut edges[1..] {
            match &mut edge.curve {
                Curve::Circle(c) => {
                    c.normal = RVector3::new(q("0"), q("999999"), q("2000")).to_real();
                    c.center.y = &c.center.y * &scale.clone().into();
                }
                Curve::Line(l) => {
                    l.origin.y = &l.origin.y * &scale.clone().into();
                    l.dir.y = &l.dir.y * &scale.clone().into();
                }
                _ => unreachable!(),
            }
        }
        for trim in face.loops[1..].iter_mut().flatten() {
            for uv in &mut trim.uv {
                uv[1] = &uv[1] * &scale;
            }
        }
        for _ in 0..2 {
            polygon_check(face, &edges).unwrap();
            let answer = check_loops(
                face,
                &edges,
                &tolerance,
                &tolerance,
                &mut Decider::default(),
            );
            decided(answer, !nested, &[OVERLAP]);
            face.loops.swap(1, 2);
        }
    }
}

/// Every circle with its normal and parameters negated: the same arcs.
fn reversed(mut def: NumericalDefinition) -> NumericalDefinition {
    for edge in &mut def.edges {
        if let Curve::Circle(circle) = &mut edge.curve {
            circle.normal.z = -&circle.normal.z;
            edge.parameters = edge.parameters.each_ref().map(|t| -t);
        }
    }
    def
}

/// Splits trim `index` of the face's boundary `boundary`, a circle about
/// a point of z = 0 with normal +z or -z and reference +x, at edge parameter
/// `at`. The new vertex is the curve point there, rounded.
fn split(def: &mut NumericalDefinition, boundary: usize, index: usize, at: Rational) {
    let trim = def.faces[0].loops[boundary][index].clone();
    let edge = def.edges[trim.edge].clone();
    let Curve::Circle(circle) = &edge.curve else {
        unreachable!()
    };
    let radius = Decider::default()
        .enclose_at(&circle.radius_sq, 1024)
        .unwrap()
        .sqrt()
        .unwrap()
        .mid();
    let center = [&circle.center.x, &circle.center.y].map(|c| c.rational_ref().unwrap().clone());
    let mut position = on_circle(&center, &radius, &at);
    if circle.normal.z.rational_ref().unwrap().sign() == Sign::Negative {
        position[1] = &(&center[1] * &q("2")) - &position[1];
    }
    let vertex = def.vertices.len();
    def.vertices.push(NumericalVertex {
        key: format!("split-{vertex}"),
        position: [position[0].clone(), position[1].clone(), q("0")],
    });
    let mut first = edge.clone();
    first.parameters[1] = at.clone();
    first.vertices[1] = vertex;
    let mut second = edge;
    second.parameters[0] = at;
    second.vertices[0] = vertex;
    second.key.push_str("-second");
    def.edges[trim.edge] = first;
    let mut later = trim.clone();
    later.edge = def.edges.len();
    def.edges.push(second);
    let trims = &mut def.faces[0].loops[boundary];
    if trim.sense == Sense::Same {
        trims[index].uv[1] = position.clone();
        later.uv[0] = position;
        trims.insert(index + 1, later);
    } else {
        trims[index].uv[0] = position.clone();
        later.uv[1] = position;
        trims.insert(index, later);
    }
}

/// Splits both arcs of the half-annulus at one parameter. Main's polygon
/// check samples each piece in eighths; split alone, the inner arc's
/// samples would leave the outer arc's polygon in the 0.005 mm band.
fn split_arcs(def: &mut NumericalDefinition, at: &Rational) {
    for key in ["half-annulus-2", "half-annulus-0"] {
        let index = def.faces[0].loops[0]
            .iter()
            .position(|trim| def.edges[trim.edge].key == key)
            .unwrap();
        split(def, 0, index, at.clone());
    }
}

#[test]
fn reversed_split_and_lifted_arcs_keep_both_answers() {
    // The hole's near end is at angle 0.0200013. Splitting the arcs at 0.02
    // puts a shared vertex 0.0000013 from it. Lifting the second half of the
    // inner arc by 2^-200 gives ends equal in projection but not in space.
    for outside in [false, true] {
        let base = strict_gap(160, outside);
        let mut cut = base.clone();
        split_arcs(&mut cut, &q("1/50"));
        let mut lifted = cut.clone();
        let second = lifted
            .edges
            .iter_mut()
            .find(|edge| edge.key == "half-annulus-2-second")
            .unwrap();
        let Curve::Circle(circle) = &mut second.curve else {
            unreachable!()
        };
        circle.center.z = pow2(-200).into();
        let mut turned = reversed(base.clone());
        split_arcs(&mut turned, &q("-1/50"));
        let outcomes: Vec<(&str, Result<(), Refusal>)> = [
            ("reversed", reversed(base)),
            ("split", cut),
            ("lifted", lifted),
            ("reversed and split", turned),
        ]
        .into_iter()
        .map(|(name, def)| (name, admit_fully(def, &recorded())))
        .collect();
        for (_, answer) in &outcomes {
            let right = match answer {
                Ok(()) => outside,
                Err(error) => {
                    !outside
                        && error.code == "numerical.invalid-trim"
                        && error.detail.contains(INSIDE)
                }
            };
            assert!(right, "outside {outside}: {outcomes:?}");
        }
    }
}

/// The definition scaled by `scale` about the origin, then moved by `shift`.
fn moved(mut def: NumericalDefinition, scale: &Rational, shift: &Uv) -> NumericalDefinition {
    let s = Real::from(scale.clone());
    let place = |p: &mut Point3| {
        p.x = &(&s * &p.x) + &Real::from(shift[0].clone());
        p.y = &(&s * &p.y) + &Real::from(shift[1].clone());
    };
    for vertex in &mut def.vertices {
        for axis in 0..2 {
            vertex.position[axis] = &(scale * &vertex.position[axis]) + &shift[axis];
        }
    }
    for edge in &mut def.edges {
        match &mut edge.curve {
            Curve::Circle(circle) => {
                place(&mut circle.center);
                circle.radius_sq = &circle.radius_sq * &(&s * &s);
            }
            Curve::Line(line) => {
                place(&mut line.origin);
                line.dir.x = &s * &line.dir.x;
                line.dir.y = &s * &line.dir.y;
            }
            _ => unreachable!(),
        }
    }
    for trim in def.faces[0].loops.iter_mut().flatten() {
        for end in &mut trim.uv {
            for axis in 0..2 {
                end[axis] = &(scale * &end[axis]) + &shift[axis];
            }
        }
    }
    def
}

#[test]
fn translated_and_scaled_copies_keep_both_answers() {
    for (scale, shift) in [
        (q("1"), uv("1000003/3", "-1000000")),
        (q("1000"), uv("0", "0")),
        (pow2(-30), uv("3", "7")),
    ] {
        for outside in [false, true] {
            let def = moved(strict_gap(160, outside), &scale, &shift);
            decided(
                admit_fully(def, &(&recorded() * &scale)),
                outside,
                &[INSIDE],
            );
        }
    }
}

#[test]
fn a_proof_cut_short_is_neither_answer_and_keeps_its_work() {
    let def = strict_gap(512, false);
    let (answer, work) = with_operation_budget(DEFAULT_WORK, || admit(def.clone(), &recorded()));
    decided(answer, false, &[INSIDE]);
    // One unit short of the proof, the call runs out of work: no body and
    // no invalid trim, and nothing spent on the proof is refunded.
    let (short, spent) = with_operation_budget(work.used - 1, || admit(def.clone(), &recorded()));
    assert!(spent.exhausted);
    assert_eq!(spent.refunded, 0);
    assert_eq!(short.unwrap_err().code, "numbers.operation-budget");
}
