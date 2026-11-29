//! An oblique offset section of SolidDraft's drawing bracket (SolidDraft
//! 0.9.0, `bent_section_exit_test`), cut the way SolidDraft's drawing cuts each
//! leg. Each leg's plane leans a rounding error off the vertical, so it cuts
//! the boss in an ellipse some 1e17 mm long whose 20 mm arcs span about one
//! unit in the last place of their binary64 angle. Where such an arc's two
//! binary64 end angles came out equal, which Apple's arctangent gave and
//! glibc's did not, the view took the arc for a whole turn, and its 1e17 mm
//! box made the view's floor and every ray test too coarse to finish within
//! the precision limit.
//!
//! The second leg of an aligned section through SolidDraft's five-hole flange
//! leans the same way, and once its view answered, its cut walls drew as
//! rational quadratics through the same unresolved angles.

use catallax_app::build_soliddraft;
use catallax_app::queries::{SectionPlane, SectionSource, section_solid};
use catallax_app::views::{DrawingCurve, face_drawing_loops, hidden_line_view, stroke_drawing};
use catallax_mesh::MeshOptions;
use catallax_numbers::{Decider, Rational, with_operation_budget};
use catallax_shapes::{Curve, RPoint3, RVector3};

const BRACKET: &str = include_str!("fixtures/bracket.json");

/// The second leg's half-space subtraction as SolidDraft built it, recorded
/// from its kernel log: the bracket less a box whose face leans 2e-17 off the
/// vertical.
const HALF_SPACE_CUT: &str = include_str!("fixtures/oblique-offset-half-space.json");

/// SolidDraft's five-hole flange as its kernel log recorded it: a disk of
/// radius 50 and height 10, a hub of radius 20 up to 25, a bore of radius 10
/// and five holes of radius 5 at radius 35, the first on the x axis.
const FLANGE: &str = include_str!("fixtures/five-hole-flange.json");

fn exact(v: f64) -> Rational {
    Rational::from_f64_exact(v).unwrap()
}

/// SolidDraft's plane for a leg from `origin` to `along` seen from the top
/// view: the leg crossed with the section's up vector, both exact, scaled so
/// that its largest component is one. The up vector is the binary64 one
/// SolidDraft folds from the leg's unit tangent (0.948..., 0.316...), `(t.u
/// t.v, t.v t.v, t.u)`, each product rounded, so the plane leans off the
/// vertical by their rounding.
fn leg_plane(origin: [i64; 3], along: [i64; 3]) -> SectionPlane {
    let up = [0.3, 0.1, 0.948_683_298_050_513_8].map(exact);
    let line: [Rational; 3] = std::array::from_fn(|i| Rational::from_i64(along[i] - origin[i]));
    let cross = |a: usize, b: usize| &(&line[a] * &up[b]) - &(&line[b] * &up[a]);
    let normal = [cross(1, 2), cross(2, 0), cross(0, 1)];
    let largest = normal.iter().map(Rational::abs).max().unwrap();
    let [x, y, z] = normal.map(|c| c.checked_div(&largest).unwrap());
    SectionPlane {
        origin: RPoint3::new(
            Rational::from_i64(origin[0]),
            Rational::from_i64(origin[1]),
            Rational::from_i64(origin[2]),
        ),
        normal: RVector3::new(x, y, z),
    }
}

#[test]
fn each_leg_of_an_oblique_offset_section_cuts_and_views_exactly() {
    let built =
        build_soliddraft(BRACKET, &MeshOptions::default(), &mut Decider::default()).unwrap();
    let model = &built.body.built.model;
    let body = built.body.built.result;
    for (name, origin, along) in [
        ("first leg", [10, 10, 0], [40, 20, 0]),
        ("second leg", [38, 26, 0], [68, 36, 0]),
    ] {
        let plane = leg_plane(origin, along);
        assert!(
            !plane.normal.z.is_zero(),
            "{name}: the plane leans off the vertical"
        );
        let mut dec = Decider::default();
        let (cut, cut_work) =
            with_operation_budget(u64::MAX, || section_solid(model, body, &plane, &mut dec));
        let cut = cut.unwrap_or_else(|e| panic!("{name} cut: {e:?}")).value;
        let (view, view_work) = with_operation_budget(u64::MAX, || {
            hidden_line_view(&cut.model, cut.body, &plane.normal, &mut dec)
        });
        eprintln!(
            "{name}: cut {} work, view {} work",
            cut_work.used, view_work.used
        );
        let view = view.unwrap_or_else(|e| panic!("{name} view: {e:?}")).value;
        for stroke in &view.strokes {
            stroke_drawing(&view, stroke, &mut dec)
                .unwrap_or_else(|e| panic!("{name} stroke: {e:?}"));
        }
    }
}

/// The view SolidDraft draws where its own exact cut refuses: the half-space
/// cut seen along the leg's binary64 view direction `(t.v, -t.u, 0)`, scaled
/// as a view direction is. Before the fix it answered on x86-64 Linux and
/// stopped at `numbers.precision-limit` on arm64 macOS.
#[test]
fn the_half_space_cut_of_the_second_leg_views_exactly() {
    let recipe = catallax_recipe::Recipe::parse(HALF_SPACE_CUT).unwrap();
    let body =
        catallax_app::build_incremental_without_display(&recipe, None, &mut Decider::default())
            .unwrap();
    let built = body.checkpoint.built();
    let (u, v) = (
        exact(0.948_683_298_050_513_8),
        exact(0.316_227_766_016_837_94),
    );
    let direction = RVector3::new(
        v.checked_div(&u).unwrap(),
        Rational::from_i64(-1),
        Rational::zero(),
    );
    let mut dec = Decider::default();
    let (view, work) = with_operation_budget(u64::MAX, || {
        hidden_line_view(&built.model, built.result, &direction, &mut dec)
    });
    eprintln!("half-space cut: view {} work", work.used);
    let view = view
        .unwrap_or_else(|e| panic!("half-space view: {e:?}"))
        .value;
    for stroke in view.strokes.iter().filter(|s| !s.smooth && !s.seam) {
        stroke_drawing(&view, stroke, &mut dec)
            .unwrap_or_else(|e| panic!("half-space stroke: {e:?}"));
    }
}

/// The second leg of SolidDraft's aligned section through its five-hole
/// flange (SolidDraft 0.9.0, `aligned_section_through_a_five_hole_flange`):
/// from the axis at height 10 to hole 3, 144 degrees round. SolidDraft folds
/// the leg's up vector in binary64 from the leg's unit tangent `t` as `(t.u
/// t.v, t.v t.v, -t.u)` on the side its cut looks from, and the plane through
/// the leg and that vector leans 4e-17 off the vertical. It cuts the walls of
/// the disk, the hub, the bore and hole 3 in ellipses some 1e18 mm long, and
/// each cut runs 10, 15 or 25 mm up a wall. Each is drawn as its chord, a vertical line,
/// never as a rational quadratic whose middle control the binary64 angles
/// put tens of millimetres off the wall, so a drawing gets no NURBS from this
/// cut: its other curves are lines and circular arcs.
#[test]
fn the_aligned_flange_section_draws_its_cut_walls_straight() {
    let recipe = catallax_recipe::Recipe::parse(FLANGE).unwrap();
    let body =
        catallax_app::build_incremental_without_display(&recipe, None, &mut Decider::default())
            .unwrap();
    let built = body.checkpoint.built();
    let hole = (-28.315_594_803_123_158_f64, 20.572_483_830_236_564_f64);
    let length = hole.0.hypot(hole.1);
    let t = (hole.0 / length, hole.1 / length);
    let up = [t.0 * t.1, t.1 * t.1, -t.0].map(exact);
    let eye = [-t.1, t.0, 0.0];
    let line = [exact(hole.0), exact(hole.1), Rational::zero()];
    let cross = |a: usize, b: usize| &(&line[a] * &up[b]) - &(&line[b] * &up[a]);
    let mut normal = [cross(1, 2), cross(2, 0), cross(0, 1)];
    let facing: f64 = normal
        .iter()
        .zip(eye)
        .map(|(n, d)| n.to_f64_nearest() * d)
        .sum();
    if facing < 0.0 {
        normal = normal.map(|n| -&n);
    }
    let largest = normal.iter().map(Rational::abs).max().unwrap();
    let [x, y, z] = normal.map(|c| c.checked_div(&largest).unwrap());
    assert!(!z.is_zero(), "the plane leans off the vertical");
    let plane = SectionPlane {
        origin: RPoint3::new(Rational::zero(), Rational::zero(), Rational::from_i64(10)),
        normal: RVector3::new(x, y, z),
    };
    let mut dec = Decider::default();
    let (cut, cut_work) = with_operation_budget(u64::MAX, || {
        section_solid(&built.model, built.result, &plane, &mut dec)
    });
    let cut = cut.unwrap_or_else(|e| panic!("cut: {e:?}")).value;
    let (view, view_work) = with_operation_budget(u64::MAX, || {
        hidden_line_view(&cut.model, cut.body, &plane.normal, &mut dec)
    });
    eprintln!(
        "five-hole flange, second leg: cut {} work, view {} work",
        cut_work.used, view_work.used
    );
    let view = view.unwrap_or_else(|e| panic!("view: {e:?}")).value;
    let mut walls = 0;
    for stroke in &view.strokes {
        let drawn = stroke_drawing(&view, stroke, &mut dec)
            .unwrap_or_else(|e| panic!("stroke: {e:?}"))
            .value;
        assert!(drawn.fit.is_none(), "{:?} is drawn exactly", stroke.source);
        match (view.model.geom().curve(stroke.curve), &drawn.curve) {
            (Curve::Ellipse(_), DrawingCurve::Line { a, b }) => {
                walls += 1;
                let rise = (b[2] - a[2]).abs();
                assert!(
                    (a[0] - b[0]).abs() < 1e-12 && (a[1] - b[1]).abs() < 1e-12,
                    "{:?} runs straight up its wall: {a:?} to {b:?}",
                    stroke.source
                );
                assert!(
                    [10.0, 15.0, 25.0].contains(&rise),
                    "{:?} rises {rise}",
                    stroke.source
                );
            }
            (Curve::Ellipse(_), other) => {
                panic!("{:?} on a wall is drawn as {other:?}", stroke.source)
            }
            (_, DrawingCurve::Nurbs { .. }) => panic!("{:?} is a NURBS", stroke.source),
            _ => {}
        }
    }
    assert!(
        walls >= 5,
        "the leg cuts the disk, the hub, the bore and both walls of hole 3: {walls} walls"
    );
    // The hatched regions' loops are drawn the same way.
    for face in cut.model.faces_of_body(cut.body) {
        let is_cap = cut
            .face_sources
            .get(&face)
            .is_some_and(|sources| sources.contains(&SectionSource::Cap(face)));
        if !is_cap {
            continue;
        }
        let loops = face_drawing_loops(&cut.model, cut.body, face, &mut dec)
            .unwrap_or_else(|e| panic!("cap loops: {e:?}"))
            .value;
        for edge in loops.iter().flatten() {
            assert!(
                !matches!(edge.drawn.curve, DrawingCurve::Nurbs { .. }),
                "{:?} of a cut region is a NURBS",
                edge.edge
            );
        }
    }
}
