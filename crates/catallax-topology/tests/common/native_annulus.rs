use super::fixture;
use catallax_numbers::Decider;
use catallax_topology::numerical::{self as n, NumericalOptions};

/// An annulus on a flat rational support, inner radius 1 and the given outer
/// radius, each rim a cubic u/v approximation of its circle. The cubic is
/// about 0.008 mm off the circle, so each rim stores about that tolerance.
pub fn native_annulus(
    outer: &str,
    use_atlas: bool,
) -> Result<n::NumericalBody, catallax_numbers::Refusal> {
    use catallax_numbers::Real;
    use catallax_shapes::{
        BSplineCurve, BSplineSurface, Point3, RationalAtlas, RationalPatch, SplineSupport, Surface,
    };
    let mut definition = fixture::annulus(outer);
    let mut dec = Decider::default();
    let patch = BSplineSurface::new(
        [1, 1],
        [
            vec![
                fixture::q("-2"),
                fixture::q("-2"),
                fixture::q("2"),
                fixture::q("2"),
            ],
            vec![
                fixture::q("-2"),
                fixture::q("-2"),
                fixture::q("2"),
                fixture::q("2"),
            ],
        ],
        [2, 2],
        [[-2, -2, 0], [-2, 2, 0], [2, -2, 0], [2, 2, 0]]
            .into_iter()
            .map(|[x, y, z]| Point3::new(x.into(), y.into(), z.into()))
            .collect(),
        vec![Real::one(); 4],
        &mut dec,
    )
    .unwrap();
    let support = if use_atlas {
        let mut components = RationalAtlas::partition(patch, [false; 2], &mut dec).unwrap();
        assert_eq!(components.len(), 1);
        SplineSupport::RationalAtlas(components.pop().unwrap())
    } else {
        SplineSupport::RationalPatch(RationalPatch::new(patch, &mut dec).unwrap())
    };
    definition.faces[0].surface = Surface::BSpline(support);
    let period = catallax_numbers::Ball::pi(128).mid() * fixture::q("2");
    let quarter = &period / &fixture::q("4");
    let knots = std::iter::repeat_n(fixture::q("0"), 4)
        .chain((1..4).flat_map(|i| {
            std::iter::repeat_n(&quarter * &catallax_numbers::Rational::from_i64(i), 3)
        }))
        .chain(std::iter::repeat_n(period, 4))
        .collect::<Vec<_>>();
    const K: &str = "0.5522847498307936";
    const M: &str = "-0.5522847498307936";
    const CONTROLS: [[&str; 2]; 13] = [
        ["1", "0"],
        ["1", K],
        [K, "1"],
        ["0", "1"],
        [M, "1"],
        ["-1", K],
        ["-1", "0"],
        ["-1", M],
        [M, "-1"],
        ["0", "-1"],
        [K, "-1"],
        ["1", M],
        ["1", "0"],
    ];
    let mut bindings = Vec::new();
    for (boundary, radius) in [(0, outer), (1, "1")] {
        let radius = fixture::q(radius);
        let controls = CONTROLS
            .into_iter()
            .map(|[u, v]| {
                Point3::new(
                    (&fixture::q(u) * &radius).into(),
                    (&fixture::q(v) * &radius).into(),
                    0.into(),
                )
            })
            .collect();
        bindings.push(n::NumericalNativeTrim {
            tag: catallax_topology::numerical::CopyTag::Independent,
            face: definition.faces[0].key.clone(),
            boundary,
            use_index: 0,
            edge: definition.edges[definition.faces[0].loops[boundary][0].edge]
                .key
                .clone(),
            curve: BSplineCurve::new(3, knots.clone(), controls, vec![Real::one(); 13], &mut dec)
                .unwrap(),
        });
    }
    n::build_with_native_trims(definition, bindings, NumericalOptions::default(), &mut dec)
}
