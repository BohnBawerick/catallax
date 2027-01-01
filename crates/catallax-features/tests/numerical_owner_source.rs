//! Owner pocket geometry retained through numerical source embedding.

use catallax_numbers::{BudgetPolicy, Decider, Rational, with_operation_budget};
use catallax_recipe::Recipe;
use catallax_shapes::Surface;
use catallax_topology::BodyKind;
use catallax_topology::numerical::{FittedBody, NumericalOptions};

#[test]
fn owner_source_preserves_open_pocket_in_numerical_embedding() {
    let ((), work) = with_operation_budget(100_000_000, || {
        let recipe = Recipe::parse(include_str!("fixtures/owner-curved-pocket.json")).unwrap();
        let mut dec = Decider::new(BudgetPolicy {
            max_work: 100_000_000,
            ..Default::default()
        });
        let built = catallax_features::evaluate(&recipe, &mut dec).unwrap();
        assert_eq!(built.model.counts(built.result).faces, 13);
        let tolerance = Rational::parse("0.0000001").unwrap();
        let (edit, shells) = catallax_features::numerical_embedding::embedded(
            &built.model,
            built.result,
            &tolerance,
            &mut dec,
        )
        .unwrap();
        let options = NumericalOptions {
            tolerance_mm: tolerance,
            vertex_tolerance_mm: None,
        };
        let body = FittedBody::measured(edit, BodyKind::Solid, &shells, options, &mut dec).unwrap();
        let body = body.edit().unwrap();
        assert_eq!(body.faces().len(), 13);
        let top: Vec<_> = (0..13)
            .filter(|face| {
                matches!(body.surface(*face), Surface::Plane(plane)
                if plane.origin.z.as_rational() == Some(Rational::from_i64(60))
                    && plane.normal.x.as_rational().is_some_and(|q| q.is_zero())
                    && plane.normal.y.as_rational().is_some_and(|q| q.is_zero()))
            })
            .collect();
        let [top] = top[..] else {
            panic!("one flat top, without a coincident downward lid");
        };
        // The plane chart is orthonormal; signed loop area therefore has mm² units.
        // The opening removes 17 * 22.67 from the 30 * 76 flat top.
        let mut twice_area = Rational::zero();
        for own in body.uses(top).unwrap().iter().flatten() {
            let [a, b] = body.use_ends(body.surface(top), own, &dec).unwrap();
            twice_area = twice_area + &a[0] * &b[1] - &b[0] * &a[1];
        }
        let area = twice_area.abs().mul_pow2(-1);
        assert!(
            (&area - &Rational::parse("1894.61").unwrap()).abs()
                <= Rational::parse("0.000001").unwrap(),
            "flat top area={area} mm²"
        );
    });
    println!(
        "correct owner source and native embedding request work={}",
        work.used
    );
}
