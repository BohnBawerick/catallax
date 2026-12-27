//! Straight swept conic patches against planes along the sweep, and against each
//! other. A patch is finite, so each meeting ends where a patch does.
use catallax_intersect::{
    Component, Contact, CurveForm, SurfacePair, curve_form, intersect_surfaces,
};
use catallax_numbers::{Decider, Rational, Real};
use catallax_shapes::{
    BSplineSurface, GeomStore, Plane, Point3, Pose, RVector3, RationalPatch, Rotation, Surface,
    Vector3,
};

#[allow(dead_code)]
mod patch_fixtures;
use patch_fixtures::{p, r};

/// The profile's controls x and z with their weights, swept from y = `from` to
/// `to`.
fn swept(profile: [[&str; 3]; 3], [from, to]: [&str; 2], dec: &mut Decider) -> RationalPatch {
    let mut controls = Vec::new();
    let mut weights = Vec::new();
    for [x, z, weight] in profile {
        for y in [from, to] {
            controls.push(p(x, y, z));
            weights.push(Real::from(r(weight)));
        }
    }
    let carrier = BSplineSurface::new(
        [2, 1],
        [
            ["0", "0", "0", "1", "1", "1"].map(r).to_vec(),
            ["0", "0", "1", "1"].map(r).to_vec(),
        ],
        [3, 2],
        controls,
        weights,
        dec,
    )
    .unwrap();
    RationalPatch::new(carrier, dec).unwrap()
}

/// z = x^2 from x = -2 to 2.
const PARABOLA: [[&str; 3]; 3] = [["-2", "4", "1"], ["0", "-4", "1"], ["2", "4", "1"]];
/// The quarter of x^2/9 + z^2/4 = 1 with x and z positive.
const ELLIPSE: [[&str; 3]; 3] = [["3", "0", "1"], ["3", "2", "1"], ["0", "2", "2"]];
/// x^2 - z^2 = 1 from z = -4/3 to 4/3, with x positive.
const HYPERBOLA: [[&str; 3]; 3] = [
    ["5/3", "-4/3", "1"],
    ["3/5", "0", "5/3"],
    ["5/3", "4/3", "1"],
];

fn poses() -> [Pose; 3] {
    let turn = |w: i64, x: i64, y: i64, z: i64| {
        let [w, x, y, z] = [w, x, y, z].map(Rational::from_i64);
        Rotation::from_quaternion(w, x, y, z).unwrap()
    };
    let by = |x: &str, y: &str, z: &str| RVector3::new(r(x), r(y), r(z));
    [
        Pose::identity(),
        Pose::from_rational(turn(2, 1, 0, 0), by("0", "0", "5")),
        Pose::from_rational(turn(1, 2, -3, 4), by("7/3", "-11/7", "13/5")),
    ]
}

fn same(a: &Point3, b: &Point3, dec: &mut Decider) -> bool {
    dec.sign(&a.minus(b).norm_squared()).is_coincident()
}

/// Both orders of the pair meet in straight pieces between the given ends alone.
fn meets(
    name: &str,
    surfaces: [&Surface; 2],
    contact: Contact,
    ends: &[[Point3; 2]],
    dec: &mut Decider,
) {
    for order in [[0, 1], [1, 0]] {
        let mut geom = GeomStore::new();
        let [a, b] = order.map(|i| geom.add_surface(surfaces[i].clone()));
        let answer = intersect_surfaces(&mut geom, a, b, dec)
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        assert!(answer.marks.is_empty(), "{name}");
        let SurfacePair::Meets(found) = answer.value else {
            panic!("{name}: no meeting");
        };
        assert_eq!(found.len(), ends.len(), "{name}");
        let mut seen = vec![false; ends.len()];
        for component in found {
            let Component::Curve {
                curve, contact: is, ..
            } = component
            else {
                panic!("{name}: a point");
            };
            assert_eq!(is, contact, "{name}");
            let [from, to] = match curve_form(&geom, curve, dec).unwrap() {
                CurveForm::BSpline(line) => line
                    .domain()
                    .map(|at| line.point_at(&Real::from(at.clone()), dec).unwrap()),
                CurveForm::PatchSection(branch) => branch.endpoints(),
                CurveForm::PatchPair(branch) => branch.endpoints(),
                other => panic!("{name}: {other:?} does not end with the patch"),
            };
            let at = ends.iter().position(|[a, b]| {
                same(&from, a, dec) && same(&to, b, dec) || same(&from, b, dec) && same(&to, a, dec)
            });
            seen[at.unwrap_or_else(|| panic!("{name}: a meeting ends elsewhere"))] = true;
        }
        assert!(seen.iter().all(|seen| *seen), "{name}");
    }
}

#[test]
fn a_plane_along_a_conic_cylinder_patch_meets_it_as_far_as_it_reaches() {
    let mut dec = Decider::default();
    // The profile, a point of the plane and its normal, both as x and z, how
    // they meet, and the profile points where they do.
    type Case = (
        &'static str,
        [[&'static str; 3]; 3],
        [&'static str; 2],
        [&'static str; 2],
        Contact,
        &'static [[&'static str; 2]],
    );
    let cases: [Case; 7] = [
        (
            "parabola crossed",
            PARABOLA,
            ["0", "1"],
            ["0", "1"],
            Contact::Crossing,
            &[["1", "1"], ["-1", "1"]],
        ),
        (
            "parabola slanted",
            PARABOLA,
            ["1", "1"],
            ["1", "-1"],
            Contact::Crossing,
            &[["1", "1"], ["0", "0"]],
        ),
        (
            "parabola touched",
            PARABOLA,
            ["5", "0"],
            ["0", "1"],
            Contact::Tangent,
            &[["0", "0"]],
        ),
        (
            "ellipse crossed",
            ELLIPSE,
            ["0", "8/5"],
            ["0", "1"],
            Contact::Crossing,
            &[["9/5", "8/5"]],
        ),
        (
            "ellipse touched",
            ELLIPSE,
            ["9/5", "8/5"],
            ["1", "2"],
            Contact::Tangent,
            &[["9/5", "8/5"]],
        ),
        (
            "hyperbola crossed",
            HYPERBOLA,
            ["0", "3/4"],
            ["0", "1"],
            Contact::Crossing,
            &[["5/4", "3/4"]],
        ),
        (
            "hyperbola touched",
            HYPERBOLA,
            ["1", "7"],
            ["1", "0"],
            Contact::Tangent,
            &[["1", "0"]],
        ),
    ];
    for (name, profile, origin, normal, contact, points) in cases {
        let patch = swept(profile, ["-2", "2"], &mut dec);
        for (turn, pose) in poses().iter().enumerate() {
            let plane = Surface::Plane(Plane {
                origin: p(origin[0], "9", origin[1]),
                normal: p(normal[0], "0", normal[1]).minus(&p("0", "0", "0")),
                ref_dir: Vector3::new(Real::zero(), Real::one(), Real::zero()),
            })
            .transformed(pose);
            let patch = Surface::BSpline(patch.clone().into()).transformed(pose);
            let ends: Vec<_> = points
                .iter()
                .map(|[x, z]| ["-2", "2"].map(|y| pose.apply_point(&p(x, y, z))))
                .collect();
            meets(
                &format!("{name}, pose {turn}"),
                [&plane, &patch],
                contact,
                &ends,
                &mut dec,
            );
        }
    }
}

/// z = x^2 and z = 2 - x^2 cross at x = 1 and -1, where both walls are.
#[test]
fn two_walls_meet_as_far_as_both_reach() {
    let mut dec = Decider::default();
    let hill = [["-2", "-2", "1"], ["0", "6", "1"], ["2", "-2", "1"]];
    let valley = swept(PARABOLA, ["-2", "2"], &mut dec);
    for (from, to, reach) in [
        ("-1", "5", ["-1", "2"]),
        ("5", "-1", ["-1", "2"]),
        ("-3", "3", ["-2", "2"]),
    ] {
        let hill = swept(hill, [from, to], &mut dec);
        for (turn, pose) in poses().iter().enumerate() {
            let walls = [&valley, &hill]
                .map(|patch| Surface::BSpline(patch.clone().into()).transformed(pose));
            let ends: Vec<_> = ["1", "-1"]
                .iter()
                .map(|x| reach.map(|y| pose.apply_point(&p(x, y, "1"))))
                .collect();
            let name = format!("walls from {from} to {to}, pose {turn}");
            meets(
                &name,
                [&walls[0], &walls[1]],
                Contact::Crossing,
                &ends,
                &mut dec,
            );
        }
    }
}
