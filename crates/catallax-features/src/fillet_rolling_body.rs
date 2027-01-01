//! Topology publication after rolling contacts meet real neighbouring faces.

use super::rolling::RolledStrip;
use super::*;
use catallax_shapes::NumericalSurfaceCut;
use catallax_topology::FaceId;

pub(super) fn material_sense(
    strip: &RolledStrip,
    tau: &Rational,
    dec: &mut Decider,
) -> Result<Sense, Refusal> {
    let half = Rational::from_ratio(1, 2).unwrap();
    let jet = strip
        .fillet
        .surface()
        .source()
        .jet_box([tau, tau], [&half, &half], 128, dec)?;
    let centre = strip
        .fillet
        .spine()
        .centre_curve()
        .evaluate_box([tau, tau], 128, dec)?;
    let normal: [Ball; 3] = std::array::from_fn(|i| {
        let (j, k) = ((i + 1) % 3, (i + 2) % 3);
        &(&jet.first[0][j] * &jet.first[1][k]) - &(&jet.first[0][k] * &jet.first[1][j])
    });
    let direction = (0..3).fold(Ball::from_rational(&q(0), 128), |sum, i| {
        &sum + &(&normal[i] * &(&jet.value[i] - &centre[i]))
    });
    let outward = if direction.lo().sign() == Sign::Positive {
        true
    } else if direction.hi().sign() == Sign::Negative {
        false
    } else {
        return Err(bad(
            "the trimmed rolling surface has an unresolved material normal",
        ));
    };
    Ok(if outward == strip.convex {
        Sense::Same
    } else {
        Sense::Reversed
    })
}

/// Where a strip goes: its edge in the body, the two supports and where each uses the edge.
pub(super) struct Seat {
    pub edge: usize,
    pub sides: [usize; 2],
    pub at: [[usize; 2]; 2],
    pub senses: [Sense; 2],
}

/// A strip between its two ends.
pub(super) struct Laid<'a> {
    pub strip: &'a RolledStrip,
    pub seat: Seat,
    /// The vertices and the strip's parameters of each rail, by side and end.
    pub vertices: [[usize; 2]; 2],
    pub taus: [[Rational; 2]; 2],
    /// Where the ends of each rail are on its support.
    pub places: [UseEnds; 2],
    /// The edge that closes the strip at each end, with its copy on the strip.
    pub ends: [(usize, BSplineCurve); 2],
}

impl Cut {
    /// The face of the body that a face of the exact body was laid out as.
    pub(super) fn support(&self, id: FaceId) -> Result<usize, Refusal> {
        self.face(&format!("{id:?}"))
            .ok_or_else(|| bad("a rolling support has no retained source face"))
    }

    pub(super) fn seat(&self, strip: &RolledStrip) -> Result<Seat, Refusal> {
        let edge = self
            .edge(&format!("{:?}", strip.source.edge))
            .ok_or_else(|| bad("the rolling strip has no retained source edge"))?;
        let [first, second] = strip.source.faces;
        let sides = [self.support(first)?, self.support(second)?];
        let at = [
            self.occurrence(sides[0], edge)?,
            self.occurrence(sides[1], edge)?,
        ];
        let senses = [0, 1].map(|side| {
            let [row, place] = at[side];
            self.uses[sides[side]][row][place].used.sense
        });
        Ok(Seat {
            edge,
            sides,
            at,
            senses,
        })
    }

    /// Ends one rail of a strip on the border edge beside that end, and returns the new
    /// vertex. A straight border may be run past its own end by `beyond` mm.
    #[allow(clippy::too_many_arguments)]
    pub(super) fn end_rail(
        &mut self,
        original: &Cut,
        (strip, seat): (&RolledStrip, &Seat),
        key: &str,
        [side, end]: [usize; 2],
        tau: &Rational,
        beyond: Option<&Rational>,
        tolerance: &Rational,
        places: &mut Parameters,
        dec: &mut Decider,
    ) -> Result<usize, Refusal> {
        let rail = strip
            .fillet
            .rail(side)
            .ok_or_else(|| bad("a rolling rail is missing"))?;
        let position = rail
            .evaluate_box([tau, tau], 128, dec)?
            .map(|value| value.mid());
        let source = &original.edit;
        let name = format!(
            "{key}/{}/rail/{}/end/{end}",
            source.edge_key(seat.edge),
            source.face_key(seat.sides[side])
        );
        let vertex = self.edit.add_vertex(&name, position.clone());
        let corner = source.edge_ends(seat.edge)[end];
        let border = neighbour(original, seat.sides[side], seat.edge, corner)?;
        let slot = usize::from(source.edge_ends(border)[1] == corner);
        let mut bounds = source.parameters(border).map(Clone::clone);
        if let (Some(beyond), Curve::Line(line)) = (beyond, source.curve(border)) {
            let speed = scalar(&line.dir.norm_squared().sqrt(), dec)?;
            if speed.is_zero() {
                return Err(bad("a border has no direction"));
            }
            let extra = beyond / &speed;
            bounds[slot] = if bounds[slot] < bounds[1 - slot] {
                &bounds[slot] - &extra
            } else {
                &bounds[slot] + &extra
            };
        }
        let t = project_with_bounds(source.curve(border), &position, bounds, tolerance, dec)
            .map_err(|error| {
                at_stage(
                    &format!("border {} contact", source.edge_key(border)),
                    error,
                )
            })?;
        let moved = |face: usize, uv: &[Rational; 2]| {
            places.insert((face, vertex), uv.clone());
        };
        self.end_at([border, slot], vertex, &t, moved, dec)?;
        Ok(vertex)
    }

    /// Puts the rails of a strip in the place of its edge and adds its face.
    pub(super) fn lay(
        &mut self,
        key: &str,
        laid: Laid<'_>,
        dec: &mut Decider,
    ) -> Result<(), Refusal> {
        let Laid {
            strip,
            seat,
            vertices,
            taus,
            places,
            ends,
        } = laid;
        let edge_key = self.edit.edge_key(seat.edge).to_owned();
        let mut rails = [0; 2];
        for (side, places) in places.into_iter().enumerate() {
            if taus[side][0] >= taus[side][1] {
                return Err(bad(
                    "the ends of a rolling strip consume or reverse its rail",
                ));
            }
            let support = seat.sides[side];
            let rail = strip
                .fillet
                .rail(side)
                .ok_or_else(|| bad("a rolling rail is missing"))?;
            let copy = if self.flat(support) {
                None
            } else {
                let surface = self.edit.surface(support);
                Some(contact(strip, side, surface, &taus[side], &places, dec)?)
            };
            rails[side] = self.edit.add_edge(
                &format!("{key}/{edge_key}/rail/{}", self.edit.face_key(support)),
                Curve::BSpline(rail.clone()),
                vertices[side],
                taus[side].clone(),
            )?;
            let sense = seat.senses[side];
            let [from, to] = places;
            let places = if sense == Sense::Same {
                [from, to]
            } else {
                [to, from]
            };
            let [row, at] = seat.at[side];
            self.uses[support][row][at] = Placed::new(rails[side], sense, places, copy);
        }
        let boundary = blend_boundary(&strip.fillet, rails, seat.senses, &taus, ends, dec)?;
        let middle = (&taus[0][0] + &taus[0][1]).mul_pow2(-1);
        self.add_face(
            &format!("{key}/blend/{edge_key}"),
            Surface::BSpline(SplineSupport::RationalAtlas(strip.fillet.surface().clone())),
            material_sense(strip, &middle, dec)?,
            boundary,
        )
    }
}

/// The copy of a rail on a support that is not flat, between the places of its ends.
fn contact(
    strip: &RolledStrip,
    side: usize,
    surface: &Surface,
    taus: &[Rational; 2],
    places: &UseEnds,
    dec: &mut Decider,
) -> Result<BSplineCurve, Refusal> {
    let mut rail = strip
        .fillet
        .parameter_rail(side)
        .ok_or_else(|| bad("a rolling contact pcurve is missing"))?;
    let lifted;
    if matches!(surface, Surface::Cylinder(_)) {
        let start = uv_at(rail, &taus[0], dec)?;
        let shift = nearest_turn(&start[0], &places[0][0]);
        if !shift.is_zero() {
            let delta = Real::from_rational(shift);
            lifted = BSplineCurve::new(
                rail.degree(),
                rail.knots().to_vec(),
                rail.controls()
                    .map(|p| Point3::new(&p.x + &delta, p.y.clone(), p.z.clone()))
                    .collect(),
                rail.weights().cloned().collect(),
                dec,
            )?;
            rail = &lifted;
        }
    }
    Ok(constrained_rail(rail, taus, places, None, dec)?.0)
}

/// Cuts a strip into a laid-out body, up to its two neighbouring faces. Junction sections
/// are supplied separately by the network.
pub(crate) fn cap_strip(
    source: &BodyEdit,
    strip: &RolledStrip,
    touching: &super::rolling::TouchingEnds,
    key: &str,
    tolerance: &Rational,
    dec: &mut Decider,
) -> Result<BodyEdit, Refusal> {
    let mut cut = Cut::of(source, dec)?;
    let original = cut.clone();
    let seat = original.seat(strip)?;
    let input = source.edge_ends(seat.edge);
    let caps = [
        end_face(&original, input[0], seat.sides)?,
        end_face(&original, input[1], seat.sides)?,
    ];
    let at_end = |end: usize, dec: &mut Decider| -> Result<NumericalSurfaceCut, Refusal> {
        let surface = source.surface(caps[end]);
        let point = point3(source.position(input[end])?);
        let seed = crate::numerical_embedding::surface_parameters(surface, &point, tolerance, dec)?;
        let seed = [q(end as i64), seed[0].clone(), seed[1].clone()];
        let cut = strip.cut_end(touching, end, surface, seed, dec);
        cut.map_err(|error| {
            let face = source.face_key(caps[end]);
            at_stage(&format!("neighbour {face} intersection"), error)
        })
    };
    let cuts = [at_end(0, dec)?, at_end(1, dec)?];
    let taus = [0, 1].map(|side| [0, 1].map(|end| cuts[end].tau_ends()[side].clone()));
    if taus.iter().any(|[from, to]| from >= to) {
        return Err(bad(
            "neighbour contacts consume or reverse the rolling rail interval",
        ));
    }
    let mut places = Parameters::new();
    let mut vertices = [[0; 2]; 2];
    for side in 0..2 {
        for end in 0..2 {
            vertices[side][end] = cut.end_rail(
                &original,
                (strip, &seat),
                key,
                [side, end],
                &taus[side][end],
                None,
                tolerance,
                &mut places,
                dec,
            )?;
        }
    }
    let mut ends = Vec::with_capacity(2);
    let mut closings = Vec::with_capacity(2);
    for (end, own) in cuts.iter().enumerate() {
        let face = caps[end];
        let edge = cut.edit.add_edge(
            &format!(
                "{key}/{}/end/{end}/{}",
                source.edge_key(seat.edge),
                source.face_key(face)
            ),
            Curve::BSpline(own.curve().clone()),
            [vertices[0][end], vertices[1][end]],
            [q(0), q(1)],
        )?;
        ends.push((edge, own.parameters()[0].clone()));
        let copy = (!cut.flat(face)).then(|| own.parameters()[1].clone());
        closings.push(Closing { face, edge, copy });
    }
    let on_support =
        [0, 1].map(|side| vertices[side].map(|vertex| places[&(seat.sides[side], vertex)].clone()));
    let laid = Laid {
        strip,
        seat,
        vertices,
        taus,
        places: on_support,
        ends: ends.try_into().expect("two ends"),
    };
    cut.lay(key, laid, dec)?;
    cut.close(closings, &places, dec)?;
    cut.finish()
}

#[cfg(test)]
mod tests {
    use super::super::tag_audit::{Stream, assert_blend_rows, flat_area, measured};
    use super::*;
    use catallax_numbers::{BudgetPolicy, with_operation_budget};
    use catallax_shapes::Pose;
    use catallax_topology::numerical::FittedBody;
    use catallax_topology::{EdgeId, Model};

    /// A block of `size` with one edge, which `pick` names, rounded at `radius` and capped
    /// by its neighbours.
    fn rolled_block_edge(
        size: &[Rational; 3],
        radius: &Rational,
        pick: impl FnOnce(&Model, &[EdgeId]) -> EdgeId,
    ) -> FittedBody {
        let (body, work) = with_operation_budget(100_000_000, || {
            let mut dec = Decider::new(BudgetPolicy {
                max_work: 100_000_000,
                ..Default::default()
            });
            let mut model = Model::default();
            let body =
                catallax_topology::block(&mut model, size.clone(), &Pose::identity()).unwrap();
            let edge = pick(&model, &model.edges_of_body(body));
            let tolerance = Rational::parse("0.0000001").unwrap();
            let (source, shells) =
                crate::numerical_embedding::embedded(&model, body, &tolerance, &mut dec).unwrap();
            let chains = super::super::rolling::construct(
                &model,
                body,
                &[edge],
                radius,
                &tolerance,
                &mut dec,
            )
            .unwrap();
            let edit = cap_strip(
                &source,
                &chains[0].strips[0],
                &Default::default(),
                "round",
                &tolerance,
                &mut dec,
            )
            .unwrap();
            measured(edit, shells, &tolerance, &mut dec)
        });
        assert!(!work.exhausted, "{work:?}");
        println!(
            "one rolling edge, real-domain caps and publication work={}",
            work.used
        );
        body
    }

    #[test]
    fn rolling_caps_replace_the_sharp_corner_in_every_original_plane_domain() {
        let body = rolled_block_edge(&[20, 30, 40].map(q), &q(1), |model, edges| {
            let on_axis = |id: &&EdgeId| {
                let edge = model.edge(**id);
                [edge.start, edge.end].into_iter().all(|vertex| {
                    let p = model.geom().position(model.vertex(vertex.unwrap()).point);
                    p.x.as_rational().is_some_and(|v| v.is_zero())
                        && p.y.as_rational().is_some_and(|v| v.is_zero())
                })
            };
            *edges.iter().find(on_axis).unwrap()
        });
        let cap_area = 600.0 - (1.0 - std::f64::consts::FRAC_PI_4);
        for (axis, coordinate, expected) in [
            (0, 0.0, 1160.0),
            (0, 20.0, 1200.0),
            (1, 0.0, 760.0),
            (1, 30.0, 800.0),
            (2, 0.0, cap_area),
            (2, 40.0, cap_area),
        ] {
            let area = flat_area(&body, axis, coordinate);
            assert!(
                (area - expected).abs() <= 0.00001,
                "axis={axis}, coordinate={coordinate}: area={area}, expected={expected}"
            );
        }
    }

    /// Property test of the producer of blend-row tags on one rolled edge
    /// (decision Q8, section 4.4): a block of random size, one of its edges
    /// rounded at a random radius, and the full check on both rails.
    #[test]
    fn the_rails_of_a_rolled_edge_are_rows_of_their_blend_face() {
        let mut random = Stream::seeded("rolled edge");
        for _ in 0..2 {
            let size = [(); 3].map(|()| q(random.between(8, 40)));
            // A radius between 1/4 and 3 mm, in quarters.
            let radius = q(random.between(1, 12)).mul_pow2(-2);
            println!(
                "size={:?} radius={radius}",
                size.each_ref().map(ToString::to_string)
            );
            let body = rolled_block_edge(&size, &radius, |_, edges| {
                edges[random.between(0, edges.len() as i64 - 1) as usize]
            });
            assert_blend_rows(&body, 1);
        }
    }

    /// The case `CATALLAX_TAG_SEED=1795205285584399198` drew. A neighbour
    /// cut's contact lies within rounding of a rolled-face chart bound that
    /// is not dyadic, and in binary64 it falls in the chart on the wrong side.
    #[test]
    fn a_contact_on_a_rounded_chart_bound_takes_the_chart_that_holds_it() {
        let size = [31, 11, 33].map(q);
        let body = rolled_block_edge(&size, &q(11).mul_pow2(-2), |_, edges| edges[4]);
        assert_blend_rows(&body, 1);
    }
}
