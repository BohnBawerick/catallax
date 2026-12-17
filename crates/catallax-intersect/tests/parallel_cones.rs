//! Cones beside parallel walls. A countersink off a cylinder's axis meets it
//! in one analytic branch over the whole cylinder circle, and countersinks of
//! one angle meet one another in a conic of their pencil.
mod common;
use common::curves::check_trace;
use common::*;

fn cone(apex: [&str; 3], up: bool, slope: &str) -> Surface {
    Surface::Cone(
        Cone::new(
            p(apex).into(),
            vi([0, 0, if up { 1 } else { -1 }]).into(),
            r(slope).into(),
            vi([1, 0, 0]).into(),
            &mut Decider::default(),
        )
        .unwrap(),
    )
}

/// The plain pair leaves the meeting to tracing, as on main; the traced
/// pair answers it.
fn traced(
    surfaces: [Surface; 2],
    reversed: bool,
) -> (GeomStore, [SurfaceId; 2], Answered<SurfacePair>) {
    let mut geom = GeomStore::new();
    let mut ids = surfaces.map(|surface| geom.add_surface(surface));
    if reversed {
        ids.reverse();
    }
    let plain = intersect_surfaces(&mut geom, ids[0], ids[1], &mut Decider::default());
    assert_eq!(
        plain.err().map(|refusal| refusal.code),
        Some("intersect.traced-pair-required")
    );
    let answer = intersect_surfaces_traced(&mut geom, ids[0], ids[1], &mut Decider::default());
    (geom, ids, answer)
}

fn one_curve(answer: Answered<SurfacePair>) -> CurveId {
    let SurfacePair::Meets(parts) = exact(answer) else {
        panic!("expected a meeting")
    };
    let [
        Component::Curve {
            curve, singular, ..
        },
    ] = parts.as_slice()
    else {
        panic!("expected one curve: {parts:?}")
    };
    assert!(singular.is_empty());
    *curve
}

/// A point of the curve on both surfaces, where the curve leaves along
/// normal(first) x normal(second).
fn runs_along_the_normals(geom: &mut GeomStore, ids: [SurfaceId; 2], curve: CurveId, at: Point3) {
    for surface in ids {
        coincident(geom.side_of(surface, &at, &mut Decider::default()));
    }
    let [first, second] = ids.map(|surface| {
        geom.surface(surface)
            .normal_at(&at, &mut Decider::default())
            .unwrap()
    });
    let point = closed(geom, at, &ids);
    let [_, leaving] = tangent_at(geom, curve, point, &mut Decider::default()).unwrap();
    assert!(matches!(
        Decider::default().sign(&leaving.dot(&first.cross(&second))),
        Outcome::Proven(StrictSign::Positive)
    ));
}

#[test]
fn a_countersink_beside_a_wall_meets_it_in_one_closed_branch() {
    // A cylinder of radius 8 about the z axis. The apexes are 6, 10, 5 and
    // sqrt(5) from its axis, inside and outside it, opening up and down.
    for (apex, up, slope) in [
        (["0", "6", "11"], true, "1"),
        (["0", "-6", "11"], false, "1"),
        (["10", "0", "-3"], true, "3/4"),
        (["3", "-4", "2"], false, "3/4"),
        (["1", "2", "0"], true, "7/4"),
    ] {
        for reversed in [false, true] {
            let (mut geom, ids, answer) = traced([cone(apex, up, slope), zc(8)], reversed);
            check_trace(&geom, one_curve(answer));
            // A caller holding the branch reads its supports' meeting there too.
            one_curve(intersect_branch_supports(
                &mut geom,
                ids[0],
                ids[1],
                &mut Decider::default(),
            ));
        }
    }
}

#[test]
fn a_countersink_apex_on_the_wall_keeps_a_refusal() {
    let (_, _, answer) = traced([cone(["8", "0", "0"], true, "1"), zc(8)], false);
    assert_eq!(answer.unwrap_err().code, "intersect.trace-native-window");
}

#[test]
fn countersinks_of_one_angle_meet_in_a_conic_of_their_pencil() {
    // Side by side at one height the pencil plane is upright: one branch of
    // a hyperbola, the meeting of two overlapping countersink mouths.
    for reversed in [false, true] {
        let (mut geom, ids, answer) = traced(
            [
                cone(["0", "0", "0"], true, "1"),
                cone(["6", "0", "0"], true, "1"),
            ],
            reversed,
        );
        let curve = one_curve(answer);
        assert!(!curve_is_closed(&geom, curve, &mut Decider::default()).unwrap());
        let Curve::Intersection(definition) = geom.curve(curve) else {
            panic!("a hyperbola branch keeps its witness")
        };
        let at = geom.position(definition.witness);
        runs_along_the_normals(&mut geom, ids, curve, at);
    }
    // An upward and a downward cone apart in height meet in an ellipse
    // between their apexes.
    for reversed in [false, true] {
        let (mut geom, ids, answer) = traced(
            [
                cone(["0", "0", "0"], true, "1"),
                cone(["2", "0", "10"], false, "1"),
            ],
            reversed,
        );
        let curve = one_curve(answer);
        assert!(matches!(geom.curve(curve), Curve::Ellipse(_)));
        let at = exact(arc_point(&geom, curve, None, None, &mut Decider::default()));
        runs_along_the_normals(&mut geom, ids, curve, at);
    }
    // Two upward countersinks, the second high above the first: their double
    // cones meet only on the second's lower nappe.
    let (_, _, answer) = traced(
        [
            cone(["0", "0", "1"], true, "1"),
            cone(["0", "-8", "11"], true, "1"),
        ],
        false,
    );
    assert!(matches!(exact(answer), SurfacePair::Disjoint));
    // Unequal slopes have no plane in their pencil and stay unsupported.
    let (mut geom, ids, answer) = traced(
        [
            cone(["0", "0", "0"], true, "1"),
            cone(["6", "0", "0"], true, "3/4"),
        ],
        false,
    );
    assert_eq!(answer.unwrap_err().code, "intersect.unsupported-pair");
    assert_eq!(
        intersect_branch_supports(&mut geom, ids[0], ids[1], &mut Decider::default())
            .unwrap_err()
            .code,
        "intersect.traced-pair-required"
    );
}
