//! One guide-normal rolling-ball construction over regular support adapters.
//! Surface recipes do not select the algorithm or qualify its numerical result.

use std::collections::{BTreeMap, BTreeSet};

use catallax_numbers::{Ball, Decider, NumericalCheck, Rational, Refusal, Sign};
use catallax_shapes::{
    NumericalCornerRun, NumericalFilletSection, NumericalFilletSpine, NumericalFilletSupport,
    NumericalRadiusLaw, NumericalSplineFillet, SplineSupport, Surface,
};
use catallax_topology::{BodyId, EdgeId, Model, Sense, VertexId};

use crate::{
    fillet_build::chains::{self, ChainEdge},
    numerical_embedding,
};

#[derive(Debug)]
pub(crate) struct RolledStrip {
    pub source: ChainEdge,
    pub fillet: NumericalSplineFillet,
    pub convex: bool,
    pub section: NumericalFilletSection,
    pub radius: Rational,
    pub offsets: [Rational; 2],
    pub law: Option<(VertexId, [Rational; 2])>,
}

/// Ends where the cylinder wall is tangent but the selected edge does not
/// continue into the rim. The index follows the source edge's vertex order.
pub(crate) type TouchingEnds = BTreeSet<(EdgeId, usize)>;

impl RolledStrip {
    pub(super) fn cut_end(
        &self,
        touching: &TouchingEnds,
        end: usize,
        neighbour: &Surface,
        seed: [Rational; 3],
        dec: &mut Decider,
    ) -> Result<catallax_shapes::NumericalSurfaceCut, Refusal> {
        if let Surface::Cylinder(cylinder) = neighbour
            && touching.contains(&(self.source.edge, end))
        {
            self.fillet
                .tangent_cylinder_cut(cylinder.clone(), seed, dec)
        } else {
            self.fillet.surface_cut(neighbour.clone(), seed, dec)
        }
    }
}

pub(crate) struct RolledChain {
    pub strips: Vec<RolledStrip>,
    pub closed: bool,
    pub checks: Vec<NumericalCheck>,
}

struct SideSeed {
    endpoints: [[Rational; 2]; 2],
    outward: [Ball; 3],
    alignment: Sign,
}

fn bad(detail: impl Into<String>) -> Refusal {
    Refusal::new("fillet.numerical-contact", detail)
}

fn cross(a: &[Ball; 3], b: &[Ball; 3]) -> [Ball; 3] {
    [
        &(&a[1] * &b[2]) - &(&a[2] * &b[1]),
        &(&a[2] * &b[0]) - &(&a[0] * &b[2]),
        &(&a[0] * &b[1]) - &(&a[1] * &b[0]),
    ]
}

fn dot(a: &[Ball; 3], b: &[Ball; 3]) -> Ball {
    &(&(&a[0] * &b[0]) + &(&a[1] * &b[1])) + &(&a[2] * &b[2])
}

fn separated_sign(value: &Ball, detail: &str) -> Result<Sign, Refusal> {
    if value.lo().sign() == Sign::Positive {
        Ok(Sign::Positive)
    } else if value.hi().sign() == Sign::Negative {
        Ok(Sign::Negative)
    } else {
        Err(bad(detail))
    }
}

fn support(
    surface: Surface,
    distance: Rational,
    endpoints: &[[Rational; 2]; 2],
    margin: &Rational,
    dec: &mut Decider,
) -> Result<NumericalFilletSupport, Refusal> {
    let surface = match surface {
        Surface::BSpline(SplineSupport::RationalAtlas(mut atlas)) if !margin.is_zero() => {
            let domain = super::domain(&atlas);
            for axis in 0..2 {
                let delta = (&endpoints[1][axis] - &endpoints[0][axis]).abs();
                if delta.is_zero() {
                    continue;
                }
                let width = &domain[axis][1] - &domain[axis][0];
                // The guide section is inside this extension: its offset
                // contacts still need room for a numerical correction.
                let fraction = &(margin * &delta).mul_pow2(1) / &width;
                atlas = NumericalFilletSpine::extended_support(&atlas, axis, &fraction, dec)?;
            }
            Surface::BSpline(SplineSupport::RationalAtlas(atlas))
        }
        other => other,
    };
    NumericalFilletSupport::new(surface, distance, dec)
}

/// A point of a ring's guide well away from the seam of a band beside it
/// whose atlas closes round the ring: of sixteen points spread along the
/// guide, the one whose band parameter is farthest from the seam. `None`
/// beside no such band.
fn off_seam_start(
    guide: &numerical_embedding::FilletGuide,
    surfaces: &[Surface; 2],
    dec: &mut Decider,
) -> Result<Option<(usize, [Rational; 3])>, Refusal> {
    for (side, surface) in surfaces.iter().enumerate() {
        let Surface::BSpline(SplineSupport::RationalAtlas(atlas)) = surface else {
            continue;
        };
        let Some(axis) = [atlas.periodic_u(), atlas.periodic_v()]
            .iter()
            .position(|closed| *closed)
        else {
            continue;
        };
        // Binary64 inverses only choose the start.
        let source = catallax_shapes::binary64::Net::read(atlas.source(), dec)?;
        let domain = atlas.source().domain();
        let region: [[f64; 2]; 2] =
            std::array::from_fn(|a| [domain[a][0].to_f64_nearest(), domain[a][1].to_f64_nearest()]);
        let [lo, hi] = region[axis];
        let [first, last] = guide.curve.domain().map(Clone::clone);
        let mut best: Option<(f64, [Rational; 3])> = None;
        for k in 0..16 {
            dec.charge_work(1)?;
            let share = Rational::from_ratio(k, 16).expect("nonzero");
            let t = &first + &(&(&last - &first) * &share);
            let point = guide
                .curve
                .evaluate_box([&t, &t], 128, dec)?
                .map(|v| v.mid());
            let target = point.each_ref().map(Rational::to_f64_nearest);
            let p = numerical_embedding::nurbs::invert(&source, target, region, None, dec)?[axis];
            let clearance = (p - lo).min(hi - p);
            if best.as_ref().is_none_or(|(most, _)| clearance > *most) {
                best = Some((clearance, point));
            }
        }
        return Ok(best.map(|(_, point)| (side, point)));
    }
    Ok(None)
}

/// Each variable edge's law: the vertex it starts from and its radii there
/// and at the other end (RECIPE.md section 4.5.2).
pub(crate) type Laws = BTreeMap<EdgeId, (VertexId, [Rational; 2])>;

/// Runs indexed by source edge, then by its start (0) and end (1).
pub(crate) type Runs = BTreeMap<EdgeId, [Option<NumericalCornerRun>; 2]>;

/// What every strip carries.
pub(crate) struct Profile<'a> {
    /// The ball's radius, or with laws the largest radius of any of them.
    pub radius: Rational,
    /// A radius law for each selected edge, or one radius for all.
    pub laws: Option<&'a Laws>,
    /// The corner the strips of one radius run into, where laws are absent.
    pub runs: Option<&'a Runs>,
    /// Only strips incident to a non-square corner need continued guides.
    pub square_corners: Option<&'a BTreeMap<VertexId, bool>>,
    /// The strips' cross-section. A strip with a run passes from it to the
    /// corner's section instead.
    pub section: NumericalFilletSection,
    /// Where each closed ring's strip starts: the ring's vertex in the
    /// numerical body, where the periodic faces beside it have their seams.
    pub ring_starts: Option<&'a BTreeMap<EdgeId, [Rational; 3]>>,
}

/// Builds candidate strips and their two contact rails. Real face-domain trims
/// and junction blends must be constructed before this becomes an admitted body.
/// No exact carrier-intersection certificate gates this construction.
#[cfg(test)]
pub(crate) fn construct(
    model: &Model,
    body: BodyId,
    selected: &[EdgeId],
    radius: &Rational,
    tolerance: &Rational,
    dec: &mut Decider,
) -> Result<Vec<RolledChain>, Refusal> {
    let profile = Profile {
        radius: radius.clone(),
        laws: None,
        runs: None,
        square_corners: None,
        section: NumericalFilletSection::Circular,
        ring_starts: None,
    };
    construct_profile(model, body, selected, &profile, tolerance, dec)
}

/// The law's radii where the guide starts and where it ends.
fn guide_radii(
    model: &Model,
    guide: &numerical_embedding::FilletGuide,
    (from, radii): &(VertexId, [Rational; 2]),
    dec: &mut Decider,
) -> Result<[Rational; 2], Refusal> {
    let from = model.geom().position(model.vertex(*from).point);
    let mut gaps = [Rational::zero(), Rational::zero()];
    for (gap, end) in gaps.iter_mut().zip(&guide.ends) {
        let d = from.minus(end);
        *gap = dec.enclose_budgeted_at(&d.dot(&d), 128)?.mid();
    }
    Ok(if gaps[0] <= gaps[1] {
        radii.clone()
    } else {
        [radii[1].clone(), radii[0].clone()]
    })
}

/// [`construct`] with a radius law or a curvature-continuous section.
pub(crate) fn construct_profile(
    model: &Model,
    body: BodyId,
    selected: &[EdgeId],
    profile: &Profile<'_>,
    tolerance: &Rational,
    dec: &mut Decider,
) -> Result<Vec<RolledChain>, Refusal> {
    let radius = &profile.radius;
    if radius.sign() != Sign::Positive || tolerance.sign() != Sign::Positive {
        return Err(bad(
            "rolling-ball radius and numerical tolerance must be positive",
        ));
    }
    let mut output = Vec::new();
    let (grouped, ()) = chains::group(
        model,
        body,
        selected,
        radius,
        tolerance,
        |_, _, _| Ok(()),
        dec,
    )?;
    crate::fillet_build::fillet_limit::check_rolling_contacts(
        model,
        body,
        selected,
        grouped.iter().flat_map(|chain| chain.edges.iter()),
        radius,
        dec,
    )?;
    for chain in grouped {
        let mut result = RolledChain {
            strips: Vec::with_capacity(chain.edges.len()),
            closed: chain.closed,
            checks: chain.checks,
        };
        for source in chain.edges {
            dec.charge_work(1)?;
            let edge = model.edge(source.edge);
            let is_ring = edge.start == edge.end;
            let arc = !is_ring
                && matches!(
                    model.geom().curve(edge.curve),
                    catallax_shapes::Curve::Circle(_)
                )
                && profile.square_corners.is_some_and(|corners| {
                    [edge.start, edge.end]
                        .into_iter()
                        .flatten()
                        .any(|vertex| corners.get(&vertex) == Some(&false))
                });
            let guide = if arc {
                numerical_embedding::corner_arc_guide(model, source.edge, tolerance, dec)?
            } else {
                numerical_embedding::fillet_guide(model, source.edge, tolerance, dec)?
            };
            let guide = match profile
                .ring_starts
                .and_then(|starts| starts.get(&source.edge))
            {
                Some(start) if is_ring => {
                    numerical_embedding::guide_started_at(guide, start, tolerance, dec)?
                }
                _ => guide,
            };
            let surfaces = source
                .faces
                .map(|face| model.geom().surface(model.face(face).surface).clone());
            // Beside a band whose atlas closes round the ring, the walk starts
            // away from the band's seam, where a point has two parameters.
            let off_seam = match is_ring {
                true => off_seam_start(&guide, &surfaces, dec)?,
                false => None,
            };
            let restarted = off_seam.is_some();
            let seam_side = off_seam.as_ref().map(|(side, _)| *side);
            let guide = match off_seam {
                Some((_, start)) => {
                    numerical_embedding::guide_restarted_smoothly(guide, &start, tolerance, dec)?
                }
                None => guide,
            };
            let tangent = guide
                .curve
                .jet_box([&Rational::zero(), &Rational::zero()], 128, dec)?
                .first;
            let end_tangent = guide
                .curve
                .jet_box([&Rational::one(), &Rational::one()], 128, dec)?
                .first;
            let speed = dot(&tangent, &tangent)
                .sqrt()
                .ok_or_else(|| bad("guide start speed cannot be enclosed"))?
                .lo()
                .min(
                    dot(&end_tangent, &end_tangent)
                        .sqrt()
                        .ok_or_else(|| bad("guide end speed cannot be enclosed"))?
                        .lo(),
                );
            if speed.sign() != Sign::Positive {
                return Err(bad("the selected edge has a singular guide endpoint"));
            }
            let law = match profile.laws {
                None => None,
                Some(laws) => {
                    let law = laws
                        .get(&source.edge)
                        .ok_or_else(|| bad("a rolled edge has no radius law"))?;
                    if is_ring {
                        return Err(bad("a radius law needs an open edge"));
                    }
                    Some(guide_radii(model, &guide, law, dec)?)
                }
            };
            // The run into a corner at one of this edge's ends, by the
            // guide's end: the guide may run the other way from the edge.
            let run = match profile.runs.and_then(|runs| runs.get(&source.edge)) {
                Some(runs) if law.is_none() && !is_ring => {
                    let start = model
                        .edge(source.edge)
                        .start
                        .ok_or_else(|| bad("a strip into a corner needs an open edge"))?;
                    let from = model.geom().position(model.vertex(start).point);
                    let mut gaps = [Rational::zero(), Rational::zero()];
                    for (gap, end) in gaps.iter_mut().zip(&guide.ends) {
                        let d = from.minus(end);
                        *gap = dec.enclose_budgeted_at(&d.dot(&d), 128)?.mid();
                    }
                    let mut ordered = runs.each_ref().map(Option::as_ref);
                    if gaps[0] > gaps[1] {
                        ordered.reverse();
                    }
                    Some(ordered)
                }
                _ => None,
            };
            // A law's strip extends past each end by twice its radius there,
            // so the law stays near its end value beyond the edge.
            let margins = match &law {
                None if is_ring => [Rational::zero(), Rational::zero()],
                None if arc => [
                    -guide.curve.domain()[0],
                    guide.curve.domain()[1] - &Rational::one(),
                ],
                None => {
                    let margin = radius.mul_pow2(1) / speed;
                    [margin.clone(), margin]
                }
                Some(radii) => {
                    let ends = [&tangent, &end_tangent].map(|t| {
                        dot(t, t)
                            .sqrt()
                            .map(|s| s.lo())
                            .ok_or_else(|| bad("guide end speed cannot be enclosed"))
                    });
                    let [start_speed, end_speed] = ends;
                    let (start_speed, end_speed) = (start_speed?, end_speed?);
                    [
                        radii[0].mul_pow2(1) / start_speed,
                        radii[1].mul_pow2(1) / end_speed,
                    ]
                }
            };
            let margin = margins[0].clone().max(margins[1].clone());
            let reference = law.as_ref().map_or_else(
                || radius.clone(),
                |radii| radii[0].clone().max(radii[1].clone()),
            );
            let seed = |side: usize, dec: &mut Decider| -> Result<SideSeed, Refusal> {
                let start = numerical_embedding::surface_parameters(
                    &surfaces[side],
                    &guide.ends[0],
                    tolerance,
                    dec,
                )?;
                // A restarted ring's guide ends where it starts.
                let end = match restarted {
                    true => start.clone(),
                    false => numerical_embedding::surface_parameters(
                        &surfaces[side],
                        &guide.ends[1],
                        tolerance,
                        dec,
                    )?,
                };
                let mut endpoints = [start, end];
                if arc && matches!(surfaces[side], Surface::Cylinder(_)) {
                    // Extrapolating wrapped angles can put the first
                    // section solve on the antipodal offset branch.
                    let shift = super::nearest_turn(&endpoints[1][0], &endpoints[0][0]);
                    endpoints[1][0] = &endpoints[1][0] + &shift;
                }
                let uv = endpoints[0].each_ref().map(|q| Ball::from_rational(q, 128));
                let [du, dv] = surfaces[side].derivatives(&uv[0], &uv[1], dec)?;
                // A restarted guide's first point is within the fit tolerance
                // of a spline support, not on it: the support's natural normal
                // there is the one at the point's parameters.
                let values = match (restarted, &surfaces[side]) {
                    (true, Surface::BSpline(_)) => cross(&du, &dv),
                    _ => {
                        let normal = surfaces[side].normal_at(&guide.ends[0], dec)?;
                        [
                            dec.enclose_budgeted_at(&normal.x, 128)?,
                            dec.enclose_budgeted_at(&normal.y, 128)?,
                            dec.enclose_budgeted_at(&normal.z, 128)?,
                        ]
                    }
                };
                let outward = if model.face(source.faces[side]).sense == Sense::Same {
                    values
                } else {
                    values.map(|v| -v)
                };
                let alignment = separated_sign(
                    &dot(&cross(&du, &dv), &outward),
                    "support chart orientation cannot be separated from the source face normal",
                )?;
                Ok(SideSeed {
                    endpoints,
                    outward,
                    alignment,
                })
            };
            let seeds = [seed(0, dec)?, seed(1, dec)?];
            let mut use_sense = None;
            for boundary in &model.face(source.faces[0]).loops {
                if let catallax_topology::Loop::Coedges(uses) = model.loop_(*boundary) {
                    for coedge in uses {
                        let coedge = model.coedge(*coedge);
                        if coedge.edge == source.edge {
                            use_sense = Some(coedge.sense);
                        }
                    }
                }
            }
            let use_sense = use_sense
                .ok_or_else(|| bad("the selected edge has no first-support occurrence"))?;
            let orientation = dot(&cross(&seeds[0].outward, &seeds[1].outward), &tangent);
            let sign = separated_sign(
                &orientation,
                "the selected edge has a smooth, singular or unresolved dihedral",
            )?;
            let convex = (sign == Sign::Positive) == (use_sense == Sense::Same);
            let offsets = seeds.each_ref().map(|seed| {
                if convex == (seed.alignment == Sign::Positive) {
                    -&reference
                } else {
                    reference.clone()
                }
            });
            let [first, second] = surfaces;
            let [first_offset, second_offset] = offsets.clone();
            let supports = [
                support(first, first_offset, &seeds[0].endpoints, &margin, dec)?,
                support(second, second_offset, &seeds[1].endpoints, &margin, dec)?,
            ];
            let initial = seeds.map(|seed| {
                std::array::from_fn(|axis| {
                    &seed.endpoints[0][axis]
                        - &(&margins[0] * &(&seed.endpoints[1][axis] - &seed.endpoints[0][axis]))
                })
            });
            // Beside a band whose atlas closes, the strip starts at the
            // station whose contact on the band lies on the band's seam, so
            // that the seam ends at the rail's vertex there.
            let (supports, initial, guide) = match seam_side {
                Some(side) => {
                    let (station, supports) = NumericalFilletSpine::seam_station(
                        supports,
                        guide.curve.clone(),
                        initial,
                        tolerance.clone(),
                        side,
                        dec,
                    )?;
                    let start = guide
                        .curve
                        .evaluate_box([&station.tau, &station.tau], 128, dec)?
                        .map(|value| value.mid());
                    let guide = numerical_embedding::guide_restarted_smoothly(
                        guide, &start, tolerance, dec,
                    )?;
                    (supports, station.parameters, guide)
                }
                None => (supports, initial, guide),
            };
            let law = match (&run, law) {
                (Some(runs), _) => Some(NumericalRadiusLaw::into_corners(
                    &guide.curve,
                    radius,
                    *runs,
                    dec,
                )?),
                (None, law) => law
                    .map(|radii| {
                        NumericalRadiusLaw::linear(&guide.curve, [&radii[0], &radii[1]], dec)
                    })
                    .transpose()?,
            };
            #[cfg(test)]
            let walk_before = catallax_numbers::current_operation_work().used;
            let range = [-&margins[0], &Rational::one() + &margins[1]];
            let walked = match law {
                None => NumericalFilletSpine::walk(
                    supports,
                    guide.curve,
                    range,
                    initial,
                    tolerance.clone(),
                    dec,
                ),
                Some(law) => NumericalFilletSpine::walk_with_law(
                    supports,
                    guide.curve,
                    range,
                    initial,
                    tolerance.clone(),
                    law,
                    dec,
                ),
            };
            let spine = walked
            .map_err(|error| {
                super::at_stage(
                    &format!(
                        "general rolling-ball contact walk for edge {:?}, supports {:?}, name {:?}, guide margin {:.6e}, convex {}",
                        source.edge, source.faces, model.edge_name(body, source.edge),
                        margin.to_f64_nearest(), convex,
                    ),
                    error,
                )
            })?;
            #[cfg(test)]
            let walk_after = catallax_numbers::current_operation_work().used;
            #[cfg(test)]
            {
                let shortest = spine
                    .nodes()
                    .windows(2)
                    .map(|pair| (&pair[0].tau, &pair[1].tau, &pair[1].tau - &pair[0].tau))
                    .min_by(|a, b| a.2.cmp(&b.2))
                    .expect("a walked strip has station spans");
                println!(
                    "rolling walk edge={:?} work={} nodes={} samples={} shortest_tau=[{:.9e},{:.9e}] width={:.9e}",
                    source.edge,
                    walk_after - walk_before,
                    spine.nodes().len(),
                    spine.samples(),
                    shortest.0.to_f64_nearest(),
                    shortest.1.to_f64_nearest(),
                    shortest.2.to_f64_nearest(),
                );
            }
            // A strip that runs into a corner passes from its own section to
            // the corner's. Every other strip keeps the profile's section.
            let section = match run {
                Some(_) => NumericalFilletSection::IntoCorner,
                None => profile.section.clone(),
            };
            // A ring's strip closes exactly where it started.
            let fitted = if is_ring && (profile.ring_starts.is_some() || seam_side.is_some()) {
                NumericalSplineFillet::fit_closed_section(spine, &section, dec)
            } else {
                NumericalSplineFillet::fit_section(spine, &section, dec)
            };
            let fillet = fitted.map_err(|error| {
                super::at_stage(
                    &format!(
                        "general strip and contact rails for edge {:?}, supports {:?}, name {:?}, guide margin {:.6e}",
                        source.edge, source.faces, model.edge_name(body, source.edge),
                        margin.to_f64_nearest(),
                    ),
                    error,
                )
            })?;
            #[cfg(test)]
            println!(
                "rolling fit edge={:?} work={} nodes={} samples={}",
                source.edge,
                catallax_numbers::current_operation_work().used - walk_after,
                fillet.spine().nodes().len(),
                fillet.spine().samples(),
            );
            result.checks.push(guide.check);
            result.strips.push(RolledStrip {
                law: profile
                    .laws
                    .and_then(|laws| laws.get(&source.edge))
                    .cloned(),
                source,
                fillet,
                convex,
                section,
                radius: radius.clone(),
                offsets,
            });
        }
        output.push(result);
    }
    Ok(output)
}

#[cfg(test)]
mod tests {
    use super::*;
    use catallax_numbers::{BudgetPolicy, with_operation_budget};
    use catallax_shapes::Point3;

    fn signed_plane_distance(
        model: &Model,
        face: catallax_topology::FaceId,
        point: &[Ball; 3],
        dec: &mut Decider,
    ) -> Ball {
        let definition = model.face(face);
        let Surface::Plane(plane) = model.geom().surface(definition.surface) else {
            panic!("box support is a plane");
        };
        let origin = [&plane.origin.x, &plane.origin.y, &plane.origin.z]
            .map(|value| dec.enclose_budgeted_at(value, 128).unwrap());
        let normal = [&plane.normal.x, &plane.normal.y, &plane.normal.z]
            .map(|value| dec.enclose_budgeted_at(value, 128).unwrap());
        let delta = std::array::from_fn(|i| &point[i] - &origin[i]);
        let value = dot(&delta, &normal);
        if definition.sense == Sense::Same {
            value
        } else {
            -value
        }
    }

    fn within(value: &Ball, expected: &Rational, tolerance: &Rational) {
        assert!((&value.lo() - expected).abs() <= *tolerance, "{value:?}");
        assert!((&value.hi() - expected).abs() <= *tolerance, "{value:?}");
    }

    #[test]
    fn owner_r5_refuses_at_the_actual_r4_side_face_before_fitting_the_rim() {
        let ((refusal, reached), work) = with_operation_budget(100_000_000, || {
            let mut dec = Decider::new(BudgetPolicy {
                max_work: 100_000_000,
                ..Default::default()
            });
            let recipe = catallax_recipe::Recipe::parse(include_str!(
                "../tests/fixtures/owner-curved-pocket.json"
            ))
            .unwrap();
            let source = crate::evaluate(&recipe, &mut dec).unwrap();
            let selection: catallax_recipe::EdgeSelection = serde_json::from_str(
                r#"[
                    {"between":[{"step":"blank","role":{"side":{"segment":"top"}}},{"step":"pocket-tool","role":{"side":{"segment":"near"}}}]},
                    {"between":[{"step":"blank","role":{"side":{"segment":"right-round"}}},{"step":"pocket-tool","role":{"side":{"segment":"near"}}}]},
                    {"between":[{"step":"blank","role":{"side":{"segment":"top"}}},{"step":"pocket-tool","role":{"side":{"segment":"far"}}}]},
                    {"between":[{"step":"blank","role":{"side":{"segment":"right-round"}}},{"step":"pocket-tool","role":{"side":{"segment":"far"}}}]},
                    {"between":[{"step":"blank","role":{"side":{"segment":"top"}}},{"step":"pocket-tool","role":{"side":{"segment":"left"}}}]},
                    {"between":[{"step":"blank","role":{"side":{"segment":"right-round"}}},{"step":"pocket-tool","role":{"side":{"segment":"right"}}}]}
                ]"#,
            )
            .unwrap();
            let selected = crate::fillet_build::select(
                &source.model,
                source.result,
                &selection,
                true,
                &[],
                &mut dec,
            )
            .unwrap();
            let reached = source
                .model
                .faces_of_body(source.result)
                .into_iter()
                .find(|face| {
                    let Surface::Plane(plane) = source
                        .model
                        .geom()
                        .surface(source.model.face(*face).surface)
                    else {
                        return false;
                    };
                    plane.origin.x.as_rational() == Some(Rational::from_i64(40))
                        && plane.normal.y.as_rational() == Some(Rational::zero())
                        && plane.normal.z.as_rational() == Some(Rational::zero())
                })
                .expect("the input body's outer x=40 side plane");
            let error = construct(
                &source.model,
                source.result,
                &selected,
                &Rational::from_i64(5),
                &Rational::parse("0.0000001").unwrap(),
                &mut dec,
            )
            .err()
            .expect("R5 must not pass the actual R4 contact limit");
            (error, reached)
        });
        println!(
            "owner all-six R5 source/selection/early-contact request work={}",
            work.used
        );
        assert!(!work.exhausted, "{work:?}");
        assert_eq!(refusal.code, crate::fillet::RADIUS_TOO_LARGE, "{refusal:?}");
        assert_eq!(
            crate::fillet::radius_limit(&refusal),
            Some(Rational::from_i64(4))
        );
        assert!(
            refusal
                .detail
                .contains(&format!("; reaches face {reached:?}")),
            "{refusal:?}"
        );
        assert!(
            refusal.detail.ends_with("; radius limit 4 mm"),
            "{refusal:?}"
        );
    }

    #[test]
    fn five_edge_owner_rim_at_r8_names_the_actual_end_wall() {
        let ((refusal, reached), work) = with_operation_budget(100_000_000, || {
            let mut dec = Decider::new(BudgetPolicy {
                max_work: 100_000_000,
                ..Default::default()
            });
            let recipe = catallax_recipe::Recipe::parse(include_str!(
                "../tests/fixtures/owner-curved-pocket.json"
            ))
            .unwrap();
            let source = crate::evaluate(&recipe, &mut dec).unwrap();
            let selection: catallax_recipe::EdgeSelection = serde_json::from_str(
                r#"[
                    {"between":[{"step":"blank","role":{"side":{"segment":"top"}}},{"step":"pocket-tool","role":{"side":{"segment":"near"}}}]},
                    {"between":[{"step":"blank","role":{"side":{"segment":"right-round"}}},{"step":"pocket-tool","role":{"side":{"segment":"near"}}}]},
                    {"between":[{"step":"blank","role":{"side":{"segment":"top"}}},{"step":"pocket-tool","role":{"side":{"segment":"far"}}}]},
                    {"between":[{"step":"blank","role":{"side":{"segment":"right-round"}}},{"step":"pocket-tool","role":{"side":{"segment":"far"}}}]},
                    {"between":[{"step":"blank","role":{"side":{"segment":"top"}}},{"step":"pocket-tool","role":{"side":{"segment":"left"}}}]}
                ]"#,
            ).unwrap();
            let selected = crate::fillet_build::select(
                &source.model,
                source.result,
                &selection,
                true,
                &[],
                &mut dec,
            )
            .unwrap();
            let reached = source
                .model
                .faces_of_body(source.result)
                .into_iter()
                .find(|face| {
                    let Surface::Plane(plane) = source
                        .model
                        .geom()
                        .surface(source.model.face(*face).surface)
                    else {
                        return false;
                    };
                    plane.origin.x.as_rational() == Some(Rational::from_i64(32))
                        && plane.normal.y.as_rational() == Some(Rational::zero())
                        && plane.normal.z.as_rational() == Some(Rational::zero())
                })
                .expect("the original input x=32 pocket end wall");
            let refusal = construct(
                &source.model,
                source.result,
                &selected,
                &Rational::from_i64(8),
                &Rational::parse("0.0000001").unwrap(),
                &mut dec,
            )
            .err()
            .expect("the R8 contact has no strict original end-rail crossing");
            (refusal, reached)
        });
        println!("owner five-edge R8 source/strip request work={}", work.used);
        assert!(!work.exhausted, "{work:?}");
        assert_eq!(refusal.code, crate::fillet::RADIUS_TOO_LARGE, "{refusal:?}");
        assert_eq!(
            crate::fillet::radius_limit(&refusal),
            Some(Rational::from_i64(8))
        );
        assert!(refusal.detail.contains("plane-contact rail"), "{refusal:?}");
        assert!(refusal.detail.contains("different topology"), "{refusal:?}");
        assert!(
            refusal
                .detail
                .contains(&format!("; reaches face {reached:?}")),
            "{refusal:?}"
        );
        assert!(
            refusal.detail.ends_with("; radius limit 8 mm"),
            "{refusal:?}"
        );
    }

    #[test]
    fn thin_wall_owner_strip_below_r4_keeps_the_requested_radius() {
        let radius = Rational::parse("3.99").unwrap();
        let tolerance = Rational::parse("0.0000001").unwrap();
        let (fillet, work) = with_operation_budget(100_000_000, || {
            let mut dec = Decider::new(BudgetPolicy {
                max_work: 100_000_000,
                ..Default::default()
            });
            let recipe = catallax_recipe::Recipe::parse(include_str!(
                "../tests/fixtures/owner-curved-pocket.json"
            ))
            .unwrap();
            let source = crate::evaluate(&recipe, &mut dec).unwrap();
            let selection: catallax_recipe::EdgeSelection = serde_json::from_str(
                r#"[{"between":[
                    {"step":"blank","role":{"side":{"segment":"right-round"}}},
                    {"step":"pocket-tool","role":{"side":{"segment":"right"}}}
                ]}]"#,
            )
            .unwrap();
            let selected = crate::fillet_build::select(
                &source.model,
                source.result,
                &selection,
                true,
                &[],
                &mut dec,
            )
            .unwrap();
            construct(
                &source.model,
                source.result,
                &selected,
                &radius,
                &tolerance,
                &mut dec,
            )
            .unwrap()
            .into_iter()
            .flat_map(|chain| chain.strips)
            .find(|strip| strip.source.edge == selected[0])
            .unwrap()
            .fillet
        });
        println!(
            "owner thin-wall R3.99 source/strip request work={}",
            work.used
        );
        assert!(!work.exhausted, "{work:?}");
        let dec = Decider::new(BudgetPolicy {
            max_work: 100_000_000,
            ..Default::default()
        });
        let expected_x = Rational::parse("35.99").unwrap();
        let expected_z = &Ball::from_rational(&Rational::from_i64(35), 128)
            + &Ball::from_rational(&Rational::from_ratio(21, 25).unwrap(), 128)
                .sqrt()
                .unwrap();
        let check_tolerance = tolerance.mul_pow2(1);
        let domain = fillet.spine().centre_curve().domain();
        let width = domain[1] - domain[0];
        for i in 0..=5 {
            let share = Rational::from_ratio(i, 5).unwrap();
            let tau = domain[0] + &(&width * &share);
            let centre = fillet
                .spine()
                .centre_curve()
                .evaluate_box([&tau, &tau], 128, &dec)
                .unwrap();
            within(&centre[0], &expected_x, &check_tolerance);
            within(
                &(&centre[2] - &expected_z),
                &Rational::zero(),
                &check_tolerance,
            );
            for j in 0..=7 {
                let v = Rational::from_ratio(j, 7).unwrap();
                let point = fillet
                    .surface()
                    .source()
                    .evaluate_box([&tau, &tau], [&v, &v], 128, &dec)
                    .unwrap();
                let square = (0..3)
                    .fold(Ball::from_rational(&Rational::zero(), 128), |sum, axis| {
                        &sum + &(&point[axis] - &centre[axis]).square()
                    });
                within(&square.sqrt().unwrap(), &radius, &check_tolerance);
            }
        }
    }

    fn check_curved_owner_strip(radius: &str) {
        let tolerance = Rational::parse("0.0000001").unwrap();
        let fillet_radius = Rational::parse(radius).unwrap();
        let (fillet, work) = with_operation_budget(100_000_000, || {
            let mut dec = Decider::new(BudgetPolicy {
                max_work: 100_000_000,
                ..Default::default()
            });
            let recipe = catallax_recipe::Recipe::parse(include_str!(
                "../tests/fixtures/owner-curved-pocket.json"
            ))
            .unwrap();
            let source = crate::evaluate(&recipe, &mut dec).unwrap();
            let selection: catallax_recipe::EdgeSelection = serde_json::from_str(
                r#"[
                {"between":[
                    {"step":"blank","role":{"side":{"segment":"right-round"}}},
                    {"step":"pocket-tool","role":{"side":{"segment":"near"}}}
                ]}
            ]"#,
            )
            .unwrap();
            let selected = crate::fillet_build::select(
                &source.model,
                source.result,
                &selection,
                true,
                &[],
                &mut dec,
            )
            .unwrap();
            construct(
                &source.model,
                source.result,
                &selected,
                &fillet_radius,
                &tolerance,
                &mut dec,
            )
            .unwrap()
            .into_iter()
            .flat_map(|chain| chain.strips)
            .find(|strip| strip.source.edge == selected[0])
            .unwrap()
            .fillet
        });
        println!(
            "curved owner source and one regular rolling strip at radius {fillet_radius} mm work={}",
            work.used
        );
        assert!(!work.exhausted, "{work:?}");

        let dec = Decider::new(BudgetPolicy {
            max_work: 100_000_000,
            ..Default::default()
        });
        let carrier = fillet.surface().source();
        let domain = fillet.spine().centre_curve().domain();
        let width = domain[1] - domain[0];
        let x = Ball::from_rational(&Rational::from_i64(15), 128);
        let z = Ball::from_rational(&Rational::from_i64(35), 128);
        let centre_y = &Rational::parse("-49.335").unwrap() - &fillet_radius;
        let radius = &Rational::from_i64(25) - &fillet_radius;
        let check_tolerance = tolerance.mul_pow2(1);
        for i in 0..=17 {
            let share = Rational::from_ratio(i, 17).unwrap();
            let tau = domain[0] + &(&width * &share);
            let centre = fillet
                .spine()
                .centre_curve()
                .evaluate_box([&tau, &tau], 128, &dec)
                .unwrap();
            within(&centre[1], &centre_y, &check_tolerance);
            let dx = &centre[0] - &x;
            let dz = &centre[2] - &z;
            within(
                &(dx.square() + dz.square()).sqrt().unwrap(),
                &radius,
                &check_tolerance,
            );
            for j in 0..=7 {
                let v = Rational::from_ratio(j, 7).unwrap();
                let point = carrier
                    .evaluate_box([&tau, &tau], [&v, &v], 128, &dec)
                    .unwrap();
                let square = (0..3)
                    .fold(Ball::from_rational(&Rational::zero(), 128), |sum, axis| {
                        &sum + &(&point[axis] - &centre[axis]).square()
                    });
                within(&square.sqrt().unwrap(), &fillet_radius, &check_tolerance);
            }
        }
    }

    #[test]
    fn curved_owner_strip_keeps_its_radius_across_both_guide_extensions() {
        check_curved_owner_strip("1");
    }

    #[test]
    fn curved_owner_strip_at_3_99_keeps_the_requested_radius() {
        check_curved_owner_strip("3.99");
    }

    #[test]
    fn rolling_box_contacts_keep_the_material_side_for_every_edge_orientation() {
        for radius in ["0.5", "1", "2", "5"] {
            let ((), work) = with_operation_budget(100_000_000, || {
                let mut dec = Decider::new(BudgetPolicy {
                    max_work: 100_000_000,
                    ..Default::default()
                });
                let radius = Rational::parse(radius).unwrap();
                let tolerance = Rational::parse("0.0000001").unwrap();
                let mut model = Model::default();
                let body = catallax_topology::block(
                    &mut model,
                    [20, 30, 40].map(Rational::from_i64),
                    &catallax_shapes::Pose::identity(),
                )
                .unwrap();
                let selected = model.edges_of_body(body);
                let chains =
                    construct(&model, body, &selected, &radius, &tolerance, &mut dec).unwrap();
                assert_eq!(
                    chains.iter().map(|chain| chain.strips.len()).sum::<usize>(),
                    12
                );
                let half = Rational::from_ratio(1, 2).unwrap();
                for chain in chains {
                    for strip in chain.strips {
                        let centre = strip
                            .fillet
                            .spine()
                            .centre_curve()
                            .evaluate_box([&half, &half], 128, &dec)
                            .unwrap();
                        for side in 0..2 {
                            within(
                                &signed_plane_distance(
                                    &model,
                                    strip.source.faces[side],
                                    &centre,
                                    &mut dec,
                                ),
                                &(-&radius),
                                &tolerance,
                            );
                            let foot = strip
                                .fillet
                                .rail(side)
                                .unwrap()
                                .evaluate_box([&half, &half], 128, &dec)
                                .unwrap();
                            within(
                                &signed_plane_distance(
                                    &model,
                                    strip.source.faces[side],
                                    &foot,
                                    &mut dec,
                                ),
                                &Rational::zero(),
                                &tolerance,
                            );
                        }
                        for across in [Rational::zero(), half.clone(), Rational::one()] {
                            let point = strip
                                .fillet
                                .surface()
                                .source()
                                .evaluate_box([&half, &half], [&across, &across], 128, &dec)
                                .unwrap();
                            let delta: [Ball; 3] = std::array::from_fn(|i| &point[i] - &centre[i]);
                            let distance = dot(&delta, &delta).sqrt().unwrap();
                            within(&distance, &radius, &tolerance);
                        }
                    }
                }
            });
            println!(
                "untrimmed box strips radius={radius} work={}; not a closed-body acceptance",
                work.used
            );
        }
    }

    #[test]
    fn nonplanar_neighbour_cut_retains_both_native_curves() {
        let ((), work) = with_operation_budget(100_000_000, || {
            let mut dec = Decider::new(BudgetPolicy {
                max_work: 100_000_000,
                ..Default::default()
            });
            let radius = Rational::one();
            let tolerance = Rational::parse("0.0000001").unwrap();
            let mut model = Model::default();
            let body = catallax_topology::block(
                &mut model,
                [20, 30, 40].map(Rational::from_i64),
                &catallax_shapes::Pose::identity(),
            )
            .unwrap();
            let edge = model
                .edges_of_body(body)
                .into_iter()
                .find(|edge| {
                    let edge = model.edge(*edge);
                    [edge.start, edge.end].into_iter().all(|vertex| {
                        let point = model.geom().position(model.vertex(vertex.unwrap()).point);
                        point.x.as_rational().is_some_and(|q| q.is_zero())
                            && point.y.as_rational().is_some_and(|q| q.is_zero())
                    })
                })
                .unwrap();
            let ends = [model.edge(edge).start, model.edge(edge).end].map(|vertex| {
                model
                    .geom()
                    .position(model.vertex(vertex.unwrap()).point)
                    .z
                    .as_rational()
                    .unwrap()
            });
            let mut chains =
                construct(&model, body, &[edge], &radius, &tolerance, &mut dec).unwrap();
            let strip = chains.remove(0).strips.remove(0);

            // Quadratic tensor patch: x,y in [-1,10], z=10+x²/100+y²/50.
            // The independent oracle below uses that equation, not the patch.
            let xy = [
                Rational::from_i64(-1),
                Rational::from_ratio(9, 2).unwrap(),
                Rational::from_i64(10),
            ];
            let squared = [1, -10, 100].map(Rational::from_i64);
            let a = Rational::from_ratio(1, 100).unwrap();
            let b = Rational::from_ratio(1, 50).unwrap();
            let mut controls = Vec::with_capacity(9);
            for i in 0..3 {
                for j in 0..3 {
                    let height = Rational::from_i64(10) + &a * &squared[i] + &b * &squared[j];
                    controls.push(Point3::new(
                        xy[i].clone().into(),
                        xy[j].clone().into(),
                        height.into(),
                    ));
                }
            }
            let surface = catallax_shapes::BSplineSurface::new(
                [2, 2],
                std::array::from_fn(|_| [0, 0, 0, 1, 1, 1].map(Rational::from_i64).to_vec()),
                [3, 3],
                controls,
                vec![catallax_numbers::Real::one(); 9],
                &mut dec,
            )
            .unwrap();
            let [atlas] = <[_; 1]>::try_from(
                catallax_shapes::RationalAtlas::partition(surface, [false, false], &mut dec)
                    .unwrap(),
            )
            .unwrap();
            let guess = (&Rational::from_i64(10) - &ends[0]) / (&ends[1] - &ends[0]);
            let foot = strip
                .fillet
                .rail(0)
                .unwrap()
                .evaluate_box([&guess, &guess], 128, &dec)
                .unwrap();
            let eleven = Rational::from_i64(11);
            let seed = [
                guess,
                &(&foot[0].mid() + &Rational::one()) / &eleven,
                &(&foot[1].mid() + &Rational::one()) / &eleven,
            ];
            let cut = strip
                .fillet
                .surface_cut(
                    Surface::BSpline(SplineSupport::RationalAtlas(atlas)),
                    seed,
                    &mut dec,
                )
                .unwrap();
            let one = Ball::from_rational(&Rational::one(), 128);
            let ten = Ball::from_rational(&Rational::from_i64(10), 128);
            let eleven = Ball::from_rational(&eleven, 128);
            let a = Ball::from_rational(&a, 128);
            let b = Ball::from_rational(&b, 128);
            let start = Ball::from_rational(&ends[0], 128);
            let length = Ball::from_rational(&(&ends[1] - &ends[0]), 128);
            for j in 0..=32 {
                let t = Rational::from_ratio(j, 32).unwrap();
                let point = cut.curve().evaluate_box([&t, &t], 128, &dec).unwrap();
                let uv = cut
                    .parameters()
                    .each_ref()
                    .map(|curve| curve.evaluate_box([&t, &t], 128, &dec).unwrap());
                let dx = &point[0] - &one;
                let dy = &point[1] - &one;
                within(
                    &(dx.square() + dy.square()).sqrt().unwrap(),
                    &radius,
                    &tolerance,
                );
                let height = &(&ten + &(&a * &point[0].square())) + &(&b * &point[1].square());
                within(&(&point[2] - &height), &Rational::zero(), &tolerance);
                let z = &start + &(&length * &uv[0][0]);
                within(&(&point[2] - &z), &Rational::zero(), &tolerance);
                for axis in 0..2 {
                    let coordinate = &(&eleven * &uv[1][axis]) - &one;
                    within(&(&point[axis] - &coordinate), &Rational::zero(), &tolerance);
                }
            }
        });
        println!("general nonplanar neighbour cut work={}", work.used);
    }
}
