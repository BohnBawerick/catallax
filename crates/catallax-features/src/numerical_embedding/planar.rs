//! Source face boundaries have no outer designation; numerical faces do.
//! Area only proposes their order. Admission still verifies containment.

use super::*;

fn unit(vector: &catallax_shapes::Vector3, dec: &Decider) -> Result<[f64; 3], Refusal> {
    let values = [
        scalar(&vector.x, dec)?,
        scalar(&vector.y, dec)?,
        scalar(&vector.z, dec)?,
    ]
    .map(|v| v.to_f64_nearest());
    let length = libm::hypot(libm::hypot(values[0], values[1]), values[2]);
    if !length.is_finite() || length <= 0.0 {
        return Err(fit_failure(
            "a planar boundary has no finite projection normal",
        ));
    }
    Ok(values.map(|v| v / length))
}

fn area(
    surface: &Surface,
    boundary: &[EdgeUse],
    edit: &BodyEdit,
    normal: [f64; 3],
    dec: &mut Decider,
) -> Result<f64, Refusal> {
    let Some(first) = boundary.first() else {
        return Ok(0.0);
    };
    let origin = &ends(first)[0];
    let relative = |uv: &[Rational; 2]| {
        std::array::from_fn::<_, 2, _>(|i| (&uv[i] - &origin[i]).to_f64_nearest())
    };
    let cross = |a: [f64; 2], b: [f64; 2]| a[0] * b[1] - a[1] * b[0];
    let mut area = 0.0;
    for trim in boundary {
        dec.charge_work(1)?;
        let mut parameters = edit.parameters(trim.edge);
        if trim.sense == Sense::Reversed {
            parameters.reverse();
        }
        let [a, b] = ends(trim).each_ref().map(relative);
        match edit.curve(trim.edge) {
            Curve::Circle(circle) => {
                let angle = (parameters[1] - parameters[0]).to_f64_nearest();
                let projection = dot(normal, unit(&circle.normal, dec)?);
                let radius_sq = scalar(&circle.radius_sq, dec)?.to_f64_nearest();
                // Green's integral for the projected arc, including its bulge.
                area += cross(a, b) + radius_sq * projection * (angle - libm::sin(angle));
            }
            Curve::BSpline(curve) => {
                let forward = parameters[0] < parameters[1];
                let [lo, hi] = if forward {
                    parameters
                } else {
                    [parameters[1], parameters[0]]
                };
                let mut previous = a;
                let mut visit = |span: &[Rational]| -> Result<(), Refusal> {
                    let low = (&span[0]).max(lo);
                    let high = (&span[1]).min(hi);
                    if low >= high {
                        return Ok(());
                    }
                    let [from, to] = if forward { [low, high] } else { [high, low] };
                    // Ranking uses eighths of each retained knot span, not an
                    // endpoint chord or a new geometric approval tolerance.
                    for i in 1..=8 {
                        dec.charge_work(1)?;
                        let t = from + &((to - from) * Rational::from_ratio(i, 8).unwrap());
                        let next = if &t == parameters[1] {
                            b
                        } else {
                            let point = curve.sample(&t, BITS, dec)?;
                            let uv = surface.parameters_of(&point, dec)?.ok_or_else(|| {
                                fit_failure("a planar boundary has no finite parameter projection")
                            })?;
                            relative(&uv.map(|v| v.mid()))
                        };
                        area += cross(previous, next);
                        previous = next;
                    }
                    Ok(())
                };
                let spans = curve.knots().windows(2);
                if forward {
                    for span in spans {
                        visit(span)?;
                    }
                } else {
                    for span in spans.rev() {
                        visit(span)?;
                    }
                }
            }
            _ => area += cross(a, b),
        }
    }
    if !area.is_finite() {
        return Err(fit_failure("a planar boundary has no finite area proposal"));
    }
    Ok(area)
}

pub(super) fn outer_first(
    surface: &Surface,
    loops: &mut [Vec<EdgeUse>],
    edit: &BodyEdit,
    dec: &mut Decider,
) -> Result<(), Refusal> {
    let Surface::Plane(plane) = surface else {
        return Ok(());
    };
    if loops.len() < 2 {
        return Ok(());
    }
    let normal = unit(&plane.normal, dec)?;
    let mut largest = (0, -1.0);
    for (index, boundary) in loops.iter().enumerate() {
        let magnitude = area(surface, boundary, edit, normal, dec)?.abs();
        if magnitude > largest.1 {
            largest = (index, magnitude);
        }
    }
    loops.swap(0, largest.0);
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use catallax_shapes::{RPoint3, RVector3};

    #[test]
    fn split_arc_bulges_determine_the_outer_loop_instead_of_endpoint_chords() {
        let q = Rational::from_i64;
        let center = RPoint3::new(q(0), q(0), q(0)).to_real();
        let normal = RVector3::new(q(0), q(0), q(1)).to_real();
        let reference = RVector3::new(q(1), q(0), q(0)).to_real();
        let circle = |radius: i64| {
            Curve::Circle(catallax_shapes::Circle {
                center: center.clone(),
                normal: normal.clone(),
                ref_dir: reference.clone(),
                radius_sq: q(radius * radius).into(),
            })
        };
        let half = Ball::pi(BITS).mid();
        let turn = half.mul_pow2(1);
        let mut edit = BodyEdit::new();
        for x in [1, 3, -3] {
            edit.add_vertex("", [q(x), q(0), q(0)]);
        }
        for (radius, ends, parameters) in [
            (1, [0, 0], [q(0), turn.clone()]),
            (3, [1, 2], [q(0), half.clone()]),
            (3, [2, 1], [half, turn]),
        ] {
            edit.add_edge("", circle(radius), ends, parameters).unwrap();
        }
        let point = |x: i64| [q(x), q(0)];
        let own = |edge: usize, sense: Sense, [a, b]: [i64; 2]| {
            EdgeUse::new(edge, sense, UseCopy::Straight([point(a), point(b)]))
        };
        let surface = Surface::Plane(Plane {
            origin: center,
            normal,
            ref_dir: reference,
        });
        let mut loops = vec![
            vec![own(0, Sense::Reversed, [1, 1])],
            vec![own(1, Sense::Same, [3, -3]), own(2, Sense::Same, [-3, 3])],
        ];
        let mut dec = Decider::default();
        outer_first(&surface, &mut loops, &edit, &mut dec).unwrap();
        let outer = area(&surface, &loops[0], &edit, [0.0, 0.0, 1.0], &mut dec).unwrap();
        let inner = area(&surface, &loops[1], &edit, [0.0, 0.0, 1.0], &mut dec).unwrap();
        assert!((outer - 18.0 * std::f64::consts::PI).abs() < 1e-12);
        assert!((inner + 2.0 * std::f64::consts::PI).abs() < 1e-12);
    }
}
