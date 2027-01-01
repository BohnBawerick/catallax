//! Topology publication of a strip rolled once round a closed edge: a
//! hole's rim or a boss's root.
//!
//! The strip starts at the ring vertex within the fit tolerance
//! ([`crate::numerical_embedding::guide_started_at`]). Each rail is a
//! closed edge, the support seams end at the rail vertices, and the
//! band's seam uses its first section at both ends of the strip.

use super::body::Laid;
use super::rolling::RolledStrip;
use super::*;
use catallax_shapes::{Line, SplineBoundary};

/// The parameters of `point` on `surface`, each angle within half a turn
/// of `near`: a seam's two uses keep their two sides.
fn support_uv(
    surface: &Surface,
    point: &[Rational; 3],
    near: &[Rational; 2],
    tolerance: &Rational,
    dec: &mut Decider,
) -> Result<[Rational; 2], Refusal> {
    let position = Point3::new(
        point[0].clone().into(),
        point[1].clone().into(),
        point[2].clone().into(),
    );
    let mut uv =
        crate::numerical_embedding::surface_parameters(surface, &position, tolerance, dec)?;
    let periodic = match surface {
        Surface::Cylinder(_) | Surface::Cone(_) => [true, false],
        Surface::Torus(_) => [true, true],
        _ => [false, false],
    };
    // The period the embedding gives a seam's two uses (`rings::close_band`).
    let turn = Ball::pi(128).mid().mul_pow2(1);
    for axis in 0..2 {
        if !periodic[axis] {
            continue;
        }
        let turns = ((&near[axis] - &uv[axis]).to_f64_nearest() / turn.to_f64_nearest()).round();
        if turns != 0.0 {
            uv[axis] = &uv[axis] + &(&turn * &q(turns as i64));
        }
    }
    Ok(uv)
}

/// The straight u/v line between `ends`, over the parameters 0 to 1.
fn uv_line(ends: [[Rational; 2]; 2], dec: &mut Decider) -> Result<BSplineCurve, Refusal> {
    BSplineCurve::new(
        1,
        vec![q(0), q(0), q(1), q(1)],
        ends.map(|[u, v]| Point3::new(u.into(), v.into(), Real::zero()))
            .to_vec(),
        vec![Real::one(); 2],
        dec,
    )
}

/// The straight line `u = tau` across the band, in the band's parameters.
fn section_line(tau: &Rational, dec: &mut Decider) -> Result<BSplineCurve, Refusal> {
    uv_line([[tau.clone(), q(0)], [tau.clone(), q(1)]], dec)
}

/// Cuts the strip rolled round a closed edge into a laid-out body.
pub(crate) fn cap_ring(
    source: &BodyEdit,
    strip: &RolledStrip,
    key: &str,
    tolerance: &Rational,
    dec: &mut Decider,
) -> Result<BodyEdit, Refusal> {
    let mut cut = Cut::of(source, dec)?;
    let original = cut.clone();
    let mut seat = original.seat(strip)?;
    let [start, end] = source.edge_ends(seat.edge);
    if start != end {
        return Err(bad("a ring strip needs a closed source edge"));
    }
    let edge_key = source.edge_key(seat.edge);
    let rail = |side: usize| {
        strip
            .fillet
            .rail(side)
            .ok_or_else(|| bad("a rolling rail is missing"))
    };
    let [lo, hi] = rail(0)?.domain().map(Clone::clone);
    // Whether the strip runs the way the ring does: compare a step along
    // each from where both start.
    let along = {
        let share = Rational::from_ratio(1, 64).unwrap();
        let ring_at = |t: &Rational| point_at(source.curve(seat.edge), t, dec);
        let [t0, t1] = source.parameters(seat.edge);
        let ring_step = {
            let a = ring_at(t0)?;
            let b = ring_at(&(t0 + &(&(t1 - t0) * &share)))?;
            std::array::from_fn::<_, 3, _>(|i| &b[i] - &a[i])
        };
        let tau = &lo + &(&(&hi - &lo) * &share);
        let a = rail(0)?.evaluate_box([&lo, &lo], 128, dec)?;
        let b = rail(0)?.evaluate_box([&tau, &tau], 128, dec)?;
        let projection = (0..3).fold(q(0), |sum, i| {
            sum + &ring_step[i] * &(&b[i].mid() - &a[i].mid())
        });
        match projection.sign() {
            Sign::Positive => true,
            Sign::Negative => false,
            Sign::Zero => return Err(bad("the ring strip's direction is unresolved")),
        }
    };
    if !along {
        seat.senses = seat.senses.map(flip);
    }
    if seat.senses[0] == seat.senses[1] {
        return Err(bad("the ring's two supports use it the same way"));
    }
    let mut starts = [0; 2];
    for side in 0..2 {
        let point = rail(side)?
            .evaluate_box([&lo, &lo], 128, dec)?
            .map(|value| value.mid());
        let support = source.face_key(seat.sides[side]);
        starts[side] = cut
            .edit
            .add_vertex(&format!("{key}/{edge_key}/rail/{support}/start"), point);
    }
    // A border that ended at the ring's vertex, a periodic support's seam,
    // now ends where that support's rail starts. Each of its uses keeps its
    // side of the seam: `moved` maps a use's old u/v there to its new one.
    let mut moved: BTreeMap<(usize, [Rational; 2]), [Rational; 2]> = BTreeMap::new();
    for side in 0..2 {
        let vertex = starts[side];
        let uses = original.uses[seat.sides[side]].iter().flatten();
        let borders: BTreeSet<_> = uses
            .map(|own| own.used.edge)
            .filter(|edge| *edge != seat.edge && source.edge_ends(*edge).contains(&start))
            .collect();
        for border in borders {
            move_border(
                &mut cut,
                source,
                border,
                [start, vertex],
                tolerance,
                &mut moved,
                dec,
            )?;
        }
    }
    let mut places = Vec::with_capacity(2);
    for side in 0..2 {
        let face = seat.sides[side];
        let [row, at] = seat.at[side];
        let position = cut.edit.position(starts[side])?;
        let old = &original.uses[face][row][at].ends;
        let place = |old: &[Rational; 2], dec: &mut Decider| match moved.get(&(face, old.clone())) {
            Some(uv) => Ok(uv.clone()),
            None => support_uv(source.surface(face), &position, old, tolerance, dec),
        };
        let [from, to] = [place(&old[0], dec)?, place(&old[1], dec)?];
        places.push(if seat.senses[side] == Sense::Same {
            [from, to]
        } else {
            [to, from]
        });
    }
    // The band's seam: its first section, from the first rail to the second.
    let carrier = strip.fillet.surface().source();
    let seam = cut.edit.add_edge(
        &format!("{key}/{edge_key}/seam"),
        Curve::BSpline(BSplineCurve::boundary(carrier, SplineBoundary::UMin)),
        starts,
        [q(0), q(1)],
    )?;
    let ends = [
        (seam, section_line(&lo, dec)?),
        (seam, section_line(&hi, dec)?),
    ];
    let laid = Laid {
        strip,
        seat,
        vertices: starts.map(|vertex| [vertex; 2]),
        taus: [[lo.clone(), hi.clone()], [lo, hi]],
        places: places.try_into().expect("two supports"),
        ends,
    };
    cut.lay(key, laid, dec)?;
    cut.finish()
}

/// Ends a border at another vertex than the ring's, with each of its uses. `moved` gets
/// where a use ended before and where it ends now.
fn move_border(
    cut: &mut Cut,
    source: &BodyEdit,
    border: usize,
    [start, vertex]: [usize; 2],
    tolerance: &Rational,
    moved: &mut BTreeMap<(usize, [Rational; 2]), [Rational; 2]>,
    dec: &mut Decider,
) -> Result<(), Refusal> {
    let ends = source.edge_ends(border);
    if ends == [start, start] {
        return Err(bad("a closed border meets the ring's vertex"));
    }
    let slot = usize::from(ends[1] == start);
    let position = cut.edit.position(vertex)?;
    // A straight seam is drawn again from the rail's start: the
    // strip's first section is square to the fitted guide, not to the
    // ring, so that start is off the old line by the guide's error.
    let straight = matches!(source.curve(border), Curve::Line(_));
    let t = if straight {
        let parameter = cut.edit.parameters(border)[slot].clone();
        cut.edit.move_end(border, slot, vertex, parameter)?;
        let [from, to] = cut.edit.edge_ends(border);
        let from = point3(cut.edit.position(from)?);
        let to = point3(cut.edit.position(to)?);
        let line = Line::new(from.clone(), to.minus(&from), dec)?;
        cut.edit
            .set_curve(border, Curve::Line(line), [q(0), q(1)])?;
        q(slot as i64)
    } else {
        let t = project(source, border, &position, tolerance, dec).map_err(|error| {
            at_stage(
                &format!("border {} contact", source.edge_key(border)),
                error,
            )
        })?;
        cut.edit.move_end(border, slot, vertex, t.clone())?;
        t
    };
    for (face, rows) in cut.uses.iter_mut().enumerate() {
        for own in rows.iter_mut().flatten() {
            if own.used.edge != border {
                continue;
            }
            let end = if own.used.sense == Sense::Same {
                slot
            } else {
                1 - slot
            };
            let old = own.ends[end].clone();
            let uv = match own.curve() {
                Some(curve) if !straight => uv_at(curve, &t, dec)?,
                _ => support_uv(source.surface(face), &position, &old, tolerance, dec)?,
            };
            moved.insert((face, old), uv.clone());
            own.set_end(end, uv);
            if straight && own.curve().is_some() {
                own.used.copy = UseCopy::Straight(own.ends.clone());
            }
        }
    }
    Ok(())
}
