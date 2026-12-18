//! Finite section authority for retained faces of numerical rounds.
//!
//! The exact model supplies support equations and the edge that selected a
//! rolling branch. The admitted body supplies the *current* clips, never a
//! replacement definition for a rolling surface. Neither is an exact solid
//! operand. A changed evaluation does not inherit this binding.
use super::*;
use crate::fillet::numerical::rolling::{RolledChain, RolledStrip};
use catallax_numbers::Real;
use catallax_numbers::Sign;
use catallax_shapes::{
    AtlasCrossing, AtlasPairMeeting, AtlasSection, Curve, RationalAtlas, SectionSurface,
    SplineSupport,
};
use catallax_topology::{FaceId, numerical::NumericalFace};

use super::CertifiedSections;

mod clip;
mod polygon;

#[derive(Debug)]
pub(crate) struct Provenance {
    original: Model,
    retained: BTreeMap<String, FaceId>,
    strips: BTreeMap<String, RolledStrip>,
}

impl Provenance {
    pub(crate) fn strip(&self, key: &str) -> Option<&catallax_shapes::NumericalSplineFillet> {
        self.strips.get(key).map(|strip| &strip.fillet)
    }

    pub(crate) fn spline(
        model: &Model,
        body: BodyId,
        step: &str,
        edge: EdgeId,
        built: crate::fillet::numerical::NumericalFilletBuilt,
    ) -> Result<(NumericalBody, Self), Refusal> {
        let mut source = Self::rolling(model, body, step, Vec::new());
        let (admitted, strip) = built.into_rolling(edge, &source.retained)?;
        source
            .strips
            .insert(format!("{step}/blend/{edge:?}"), strip);
        Ok((admitted, source))
    }

    pub(crate) fn rolling(
        model: &Model,
        body: BodyId,
        step: &str,
        chains: Vec<RolledChain>,
    ) -> Self {
        let retained = model
            .faces_of_body(body)
            .into_iter()
            .map(|id| (format!("{id:?}"), id))
            .collect();
        let strips = chains
            .into_iter()
            .flat_map(|chain| chain.strips)
            .map(|strip| (format!("{step}/blend/{:?}", strip.source.edge), strip))
            .collect();
        Self {
            original: model.clone(),
            retained,
            strips,
        }
    }
}

enum Authority<'a> {
    Retained(&'a RationalAtlas),
    Rolling(&'a RolledStrip),
    Skin,
}

fn authority<'a>(
    source: Option<&'a Provenance>,
    face: &NumericalFace,
) -> Result<Authority<'a>, Refusal> {
    let (Some(source), Surface::BSpline(SplineSupport::RationalAtlas(stored))) =
        (source, &face.surface)
    else {
        return Ok(Authority::Skin);
    };
    if let Some(&id) = source.retained.get(&face.key) {
        let original = source.original.face(id);
        if let Surface::BSpline(SplineSupport::RationalAtlas(atlas)) =
            source.original.geom().surface(original.surface)
            && stored.shares_definition_nodes(atlas)
            && original.sense == face.sense
        {
            return Ok(Authority::Retained(atlas));
        }
    } else if let Some(strip) = source.strips.get(&face.key) {
        if stored.shares_definition_nodes(strip.fillet.surface()) {
            return Ok(Authority::Rolling(strip));
        }
    } else {
        return Ok(Authority::Skin);
    }
    Err(refuse(
        "boolean.tolerant-stale-definition",
        format!(
            "face {} no longer has its original oriented carrier",
            face.key
        ),
    ))
}

/// Complete records on the finite carrier domains. Physical clipping can
/// remove components, never add them. In particular no edge hits does not
/// imply that the faces are apart.
enum Section {
    Apart,
    Analytic(AtlasSection),
    /// A spline tool meets the face; its pieces have no stepped reading yet.
    Pair,
}

fn section(atlas: &RationalAtlas, tool: &Surface, dec: &mut Decider) -> Result<Section, Refusal> {
    if let Some(surface) = SectionSurface::of(tool) {
        let found = atlas.sections_for_tracing(&surface, dec)?;
        if found.points().is_empty()
            && found.branches().is_empty()
            && found.curves().next().is_none()
        {
            return Ok(Section::Apart);
        }
        return Ok(Section::Analytic(found));
    }
    if let Surface::BSpline(SplineSupport::RationalAtlas(second)) = tool {
        let found = atlas.patch_meeting_with_border(second, dec)?;
        if let AtlasPairMeeting::Touch { refusal, .. } = found {
            // A touching tool has no stepped reading either.
            return Err(refusal);
        }
        if matches!(&found, AtlasPairMeeting::Cells(cells) if cells.branches().is_empty()) {
            return Ok(Section::Apart);
        }
        return Ok(Section::Pair);
    }
    Err(refuse(
        "boolean.tolerant-tool-section",
        "the tool has no certified finite section equations",
    ))
}

struct Events {
    entering: Vec<AtlasCrossing>,
    leaving: Vec<AtlasCrossing>,
}

fn edge_events(
    atlas: &RationalAtlas,
    clip: &clip::Clip<'_>,
    sense: Sense,
    model: &Model,
    id: EdgeId,
    dec: &mut Decider,
) -> Result<Events, Refusal> {
    let edge = model.edge(id);
    let (Curve::Line(_), Some(a), Some(b)) = (model.geom().curve(edge.curve), edge.start, edge.end)
    else {
        return Err(refuse(
            "boolean.tolerant-tool-section",
            format!("tool edge {id:?} needs a finite curve/atlas proof"),
        ));
    };
    if edge.tolerance.is_some()
        || model.vertex(a).tolerance.is_some()
        || model.vertex(b).tolerance.is_some()
    {
        return Err(refuse(
            "boolean.tolerant-tool-section",
            format!("tool edge {id:?} has uncertain endpoints"),
        ));
    }
    let [start, end] = [a, b].map(|v| model.geom().position(model.vertex(v).point));
    let direction = end.minus(&start);
    let mut events = Events {
        entering: Vec::new(),
        leaving: Vec::new(),
    };
    for hit in atlas.segment_crossings(&start, &end, dec)? {
        let mut kept = false;
        for (_, uv) in &hit.preimages {
            kept |= clip.contains(uv, dec)?;
        }
        if kept {
            let positive = clip::sign(&hit.normal.dot(&direction), dec)? == Sign::Positive;
            if positive == (sense == Sense::Same) {
                events.leaving.push(hit);
            } else {
                events.entering.push(hit);
            }
        }
    }
    Ok(events)
}

// The closed box of the tool's vertices. A planar polyhedral tool lies in it.
fn reach(model: &Model, tool: BodyId, dec: &mut Decider) -> Result<[[Rational; 2]; 3], Refusal> {
    let mut region: Option<[[Rational; 2]; 3]> = None;
    for vertex in model.vertices_of_body(tool) {
        dec.charge_work(1)?;
        let p = model.geom().position(model.vertex(vertex).point);
        let mut corner = Vec::with_capacity(3);
        for x in [&p.x, &p.y, &p.z] {
            let b = dec.enclose_at(x, 64)?;
            corner.push([b.lo(), b.hi()]);
        }
        let corner: [[Rational; 2]; 3] = corner.try_into().expect("three coordinates");
        region = Some(match region {
            None => corner,
            Some(r) => std::array::from_fn(|i| {
                [
                    r[i][0].clone().min(corner[i][0].clone()),
                    r[i][1].clone().max(corner[i][1].clone()),
                ]
            }),
        });
    }
    region.ok_or_else(|| refuse("boolean.tolerant-rolling-tool", "the tool has no vertices"))
}

pub(crate) struct Incidence {
    face: usize,
    edge: EdgeId,
    hits: Events,
}

// A transverse tool edge through an original face proves the implicit
// walker will need a section it cannot construct. On a miss (including a
// loop entirely inside a face) this is not a separation proof. The ordinary
// Boolean must still get its full allowance, and may request a section later.
pub(crate) fn incidence(
    body: &NumericalBody,
    source: &Provenance,
    model: &Model,
    tool: BodyId,
    dec: &mut Decider,
) -> Option<Incidence> {
    if source.strips.is_empty() {
        return None;
    }
    catallax_numbers::refund_on_refusal(|| {
        let mut edges = None;
        for (i, face) in body.definition().faces.iter().enumerate() {
            let Ok(Authority::Retained(atlas)) = authority(Some(source), face) else {
                continue;
            };
            let clip = clip::Clip::new(body, face);
            for &edge in edges
                .get_or_insert_with(|| model.edges_of_body(tool))
                .iter()
            {
                dec.charge_work(1).map_err(|_| ())?;
                let hits =
                    edge_events(atlas, &clip, face.sense, model, edge, dec).map_err(|_| ())?;
                if !hits.entering.is_empty() || !hits.leaving.is_empty() {
                    return Ok(Incidence {
                        face: i,
                        edge,
                        hits,
                    });
                }
            }
        }
        Err(())
    })
    .ok()
}

// Keep the tool's original planes and finite edge endpoints in scope beside
// the embedding. Each fitted face the tool may reach needs a certified record:
// its complete sections, with no closed piece left inside both faces, and the
// tool edges that go through it. The Boolean steps the open pieces between
// those ends on local carrier readings.
pub(crate) fn prepare(
    body: &NumericalBody,
    source: &Provenance,
    model: &Model,
    tool: BodyId,
    mut incidence: Option<Incidence>,
    dec: &mut Decider,
) -> Result<CertifiedSections, Refusal> {
    let mut certified = CertifiedSections {
        faces: BTreeSet::new(),
        radius: f64::INFINITY,
        crossings: Vec::new(),
        arcs: Vec::new(),
    };
    let mut tool_edges = None;
    let mut tool_faces = None;
    let mut tool_box = None;
    for (index, face) in body.definition().faces.iter().enumerate() {
        if !matches!(face.surface, Surface::BSpline(_)) {
            continue;
        }
        let atlas = match authority(Some(source), face)? {
            Authority::Skin => {
                return Err(refuse(
                    "boolean.tolerant-fitted-face",
                    format!("face {} has no retained surface definition", face.key),
                ));
            }
            Authority::Rolling(strip) => {
                if strip.law.is_some()
                    || strip.section != catallax_shapes::NumericalFilletSection::Circular
                    || strip.offsets.iter().any(|d| d.abs() != strip.radius)
                {
                    return Err(refuse(
                        "boolean.tolerant-rolling-law",
                        format!("face {} needs a section proof for its own law", face.key),
                    ));
                }
                if tool_box.is_none() {
                    tool_box = Some(reach(model, tool, dec)?);
                }
                let region = tool_box.as_ref().expect("the tool box was just set");
                let proof = strip.fillet.rolling_cover_near(region, dec)?;
                if proof.intervals().len() == 0 {
                    // Every station is proved apart from the tool's box.
                    certified.faces.insert(face.key.clone());
                    continue;
                }
                if proof.error_mm() > &body.tolerances().cap_mm {
                    return Err(refuse(
                        "boolean.tolerant-rolling-cap",
                        format!("the certified carrier of {} exceeds the body cap", face.key),
                    ));
                }
                let band = polygon::Band {
                    body,
                    source,
                    face,
                    strip,
                    proof: &proof,
                };
                for &id in tool_faces
                    .get_or_insert_with(|| model.faces_of_body(tool))
                    .iter()
                {
                    let Surface::Plane(plane) = model.geom().surface(model.face(id).surface) else {
                        return Err(refuse(
                            "boolean.tolerant-rolling-tool",
                            "a nonplanar tool requires a regular surface-pair cover",
                        ));
                    };
                    let count = band.clip(model, id, plane, dec).map_err(|mut error| {
                        error.detail =
                            format!("{} against tool face {id:?}: {}", face.key, error.detail);
                        error
                    })?;
                    certified
                        .arcs
                        .push((face.key.clone(), format!("{id:?}"), count));
                }
                let Surface::BSpline(support) = &face.surface else {
                    unreachable!("a rolling face is a spline")
                };
                let local =
                    super::geometry::Local::of(support, strip.radius.to_f64_nearest(), dec)?;
                let clip = clip::Clip::new(body, face);
                for &edge in tool_edges
                    .get_or_insert_with(|| model.edges_of_body(tool))
                    .iter()
                {
                    for point in band_crossings(&local, &clip, model, edge, dec)? {
                        certified
                            .crossings
                            .push((format!("{edge:?}"), face.key.clone(), point));
                    }
                }
                certified.radius = certified.radius.min(strip.radius.to_f64_nearest());
                certified.faces.insert(face.key.clone());
                continue;
            }
            Authority::Retained(atlas) => atlas,
        };
        let clip = clip::Clip::new(body, face);
        for &edge in tool_edges
            .get_or_insert_with(|| model.edges_of_body(tool))
            .iter()
        {
            dec.charge_work(1)?;
            let hits = if let Some(known) =
                incidence.take_if(|hit| hit.face == index && hit.edge == edge)
            {
                known.hits
            } else {
                edge_events(atlas, &clip, face.sense, model, edge, dec).map_err(|mut error| {
                    error.detail = format!(
                        "face {} against tool edge {edge:?}: {}",
                        face.key, error.detail
                    );
                    error
                })?
            };
            for hit in hits.entering.iter().chain(&hits.leaving) {
                certified.crossings.push((
                    format!("{edge:?}"),
                    face.key.clone(),
                    super::geometry::point64(&hit.point, dec)?,
                ));
            }
        }
        for &id in tool_faces
            .get_or_insert_with(|| model.faces_of_body(tool))
            .iter()
        {
            dec.charge_work(1)?;
            let surface = model.geom().surface(model.face(id).surface);
            let found_section = section(atlas, surface, dec)?;
            let closed = match found_section {
                Section::Apart => false,
                Section::Analytic(found) => {
                    found.curves().any(|(curve, _)| {
                        let [a, b] = [curve.control(0), curve.control(curve.control_count() - 1)];
                        a.x.same_definition(&b.x)
                            && a.y.same_definition(&b.y)
                            && a.z.same_definition(&b.z)
                    }) || found.branches().iter().any(|branch| branch.is_closed())
                        || !found.points().is_empty()
                }
                Section::Pair => true,
            };
            if closed {
                return Err(refuse(
                    "boolean.tolerant-section-loop",
                    format!(
                        "face {} meets tool face {id:?} in a closed piece or a contact; it needs a seeded trace",
                        face.key
                    ),
                ));
            }
        }
        certified.faces.insert(face.key.clone());
    }
    if certified.radius == f64::INFINITY {
        certified.radius = 1.0;
    }
    Ok(certified)
}

// Where a tool edge goes through a rolling face: binary64 sign changes of the
// distance along the carrier's normal, near the carrier and inside the face.
// These propose the ends of the open pieces. The band's certified clipped arc
// counts check them: a missed or extra end leaves a count unmatched, and
// admission proves every edge stepped from them.
fn band_crossings(
    local: &super::geometry::Local,
    clip: &clip::Clip<'_>,
    model: &Model,
    id: EdgeId,
    dec: &mut Decider,
) -> Result<Vec<[f64; 3]>, Refusal> {
    use super::geometry::{distance, dot, lerp, sub};
    let edge = model.edge(id);
    let (Curve::Line(_), Some(a), Some(b)) = (model.geom().curve(edge.curve), edge.start, edge.end)
    else {
        return Err(refuse(
            "boolean.tolerant-tool-section",
            format!("tool edge {id:?} needs a finite curve/band proof"),
        ));
    };
    let [start, end] = [a, b]
        .map(|v| super::geometry::point64(&model.geom().position(model.vertex(v).point), dec));
    let (start, end) = (start?, end?);
    const SAMPLES: usize = 512;
    dec.charge_work(SAMPLES as u64)?;
    let read = |t: f64| {
        let p = lerp(start, end, t);
        local
            .foot(p)
            .map(|(uv, q, normal)| (dot(sub(p, q), normal), distance(p, q), uv))
    };
    let near = 4.0 * local.radius();
    let mut found: Vec<[f64; 3]> = Vec::new();
    let mut previous = read(0.0);
    for k in 1..=SAMPLES {
        let t = k as f64 / SAMPLES as f64;
        let next = read(t);
        if let (Some((s0, d0, _)), Some((s1, d1, _))) = (previous, next)
            && s0.signum() != s1.signum()
            && d0 <= near
            && d1 <= near
        {
            let (mut lo, mut hi) = ((k - 1) as f64 / SAMPLES as f64, t);
            for _ in 0..80 {
                let mid = 0.5 * (lo + hi);
                match read(mid) {
                    Some((s, ..)) if s.signum() == s0.signum() => lo = mid,
                    Some(_) => hi = mid,
                    None => break,
                }
            }
            let t = 0.5 * (lo + hi);
            if let Some((_, gap, uv)) = read(t)
                && gap <= 1e-9
                && let [Some(u), Some(v)] = uv.map(Rational::from_f64_exact)
            {
                let point = [Real::from_rational(u), Real::from_rational(v)];
                if clip.contains(&point, dec)? {
                    let p = lerp(start, end, t);
                    if found.iter().all(|q| distance(*q, p) > 1e-9) {
                        found.push(p);
                    }
                }
            }
        }
        previous = next;
    }
    Ok(found)
}

#[cfg(test)]
mod tests {
    use super::*;
    use catallax_shapes::Pose;

    #[test]
    fn replay_cannot_lend_a_rolling_definition_to_another_fit() {
        let mut model = Model::default();
        let body = catallax_topology::block(
            &mut model,
            [4, 5, 6].map(Rational::from_i64),
            &Pose::identity(),
        )
        .unwrap();
        let edge = model.edges_of_body(body)[0];
        let key = format!("round/blend/{edge:?}");
        let roll = |radius: &str| {
            let chains = crate::fillet::numerical::rolling::construct(
                &model,
                body,
                &[edge],
                &Rational::parse(radius).unwrap(),
                &Rational::parse("0.0000001").unwrap(),
                &mut Decider::default(),
            )
            .unwrap();
            Provenance::rolling(&model, body, "round", chains)
        };
        let original = roll("1/10");
        let strip = &original.strips[&key];
        let face = NumericalFace {
            key,
            surface: Surface::BSpline(SplineSupport::RationalAtlas(strip.fillet.surface().clone())),
            sense: Sense::Same,
            loops: Vec::new(),
        };
        assert!(matches!(authority(None, &face), Ok(Authority::Skin)));
        assert!(matches!(
            authority(Some(&original), &face),
            Ok(Authority::Rolling(_))
        ));
        for replay in [roll("1/5"), roll("1/10")] {
            let Err(error) = authority(Some(&replay), &face) else {
                panic!("a face key alone cannot authorize a different fit");
            };
            assert_eq!(error.code, "boolean.tolerant-stale-definition");
        }
    }
}
