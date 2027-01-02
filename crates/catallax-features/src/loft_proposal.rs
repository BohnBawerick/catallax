//! An editor's proposal of loft correspondence (RECIPE.md section 4.12.2):
//! which loops pair and where each loop starts.
//!
//! The recipe keeps correspondence explicit; this only proposes the start ids
//! an editor writes. It follows the idea of solidcore's
//! `sweep/loft_sections.rs` `match_loft_sections` (Apache-2.0): pair loops,
//! then choose the start that best aligns corresponding points. Here the
//! points are those of Catallax's own correspondence law, so the proposal
//! minimizes the twist of the loft the recipe will actually build.

use catallax_numbers::{Decider, Real, Refusal};
use catallax_recipe::{ElementId, LoftSection, Operation, Recipe, StepId};

/// Samples per loop at which correspondence is compared.
const SAMPLES: usize = 48;

type V = [f64; 3];

/// Proposed loft sections.
#[derive(Clone, Debug, PartialEq)]
pub struct LoftProposal {
    /// One section per profile, in the given order, with proposed starts.
    pub sections: Vec<LoftSection>,
    /// Loops, as (section, place in its start list), that wind against the
    /// first section's corresponding loop. The loft refuses such a
    /// correspondence; the editor must reverse the loop first.
    pub reversed: Vec<(usize, usize)>,
}

struct Candidate {
    start: ElementId,
    points: Vec<V>,
}

struct LoopSamples {
    depth: usize,
    candidates: Vec<Candidate>,
    centre: V,
    radius: f64,
    normal: V,
}

fn sub(a: V, b: V) -> V {
    std::array::from_fn(|i| a[i] - b[i])
}

fn dot(a: V, b: V) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

fn mean(points: &[V]) -> V {
    let n = points.len() as f64;
    std::array::from_fn(|i| points.iter().map(|p| p[i]).sum::<f64>() / n)
}

fn coordinate(x: &Real, dec: &mut Decider) -> Result<f64, Refusal> {
    Ok(dec.enclose_budgeted_at(x, 128)?.mid().to_f64_nearest())
}

/// The loop's points at equal steps of the common loop parameter, starting
/// at `start`, under the rational chart law of RECIPE.md section 4.12.
fn samples(
    profile: &crate::Profile,
    lp: &catallax_recipe::Loop,
    start: &ElementId,
    dec: &mut Decider,
) -> Result<Vec<V>, Refusal> {
    let (charts, _, _) = crate::loft::charts::build(profile, lp, start, dec)?;
    let mut points = Vec::with_capacity(SAMPLES);
    for k in 0..SAMPLES {
        let u = k as f64 / SAMPLES as f64;
        let chart = charts
            .iter()
            .find(|chart| u < chart.bounds[1].to_f64_nearest())
            .unwrap_or_else(|| charts.last().expect("a nonempty loop"));
        let [lo, hi] = chart.bounds.each_ref().map(|b| b.to_f64_nearest());
        let t = (u - lo) / (hi - lo);
        let mut h = Vec::new();
        for (p, w) in chart.curve.controls().zip(chart.curve.weights()) {
            let w = coordinate(w, dec)?;
            h.push([
                coordinate(&p.x, dec)? * w,
                coordinate(&p.y, dec)? * w,
                coordinate(&p.z, dec)? * w,
                w,
            ]);
        }
        for level in 1..h.len() {
            for i in 0..h.len() - level {
                catallax_numbers::tick();
                h[i] = std::array::from_fn(|axis| (1.0 - t) * h[i][axis] + t * h[i + 1][axis]);
            }
        }
        points.push([h[0][0] / h[0][3], h[0][1] / h[0][3], h[0][2] / h[0][3]]);
    }
    Ok(points)
}

fn section(recipe: &Recipe, id: &StepId, dec: &mut Decider) -> Result<Vec<LoopSamples>, Refusal> {
    let Some(Operation::Sketch { plane, loops }) = recipe.step(id).map(|s| &s.op) else {
        return Err(Refusal::new(
            "loft.sections",
            format!("loft section {id} is not a sketch"),
        ));
    };
    let profile = crate::Profile::new(plane, loops, dec)?;
    let mut result = Vec::with_capacity(loops.len());
    for lp in loops {
        let first =
            lp.0.first()
                .ok_or_else(|| Refusal::new("loft.sections", "an empty sketch loop"))?
                .id();
        let depth = profile
            .loops
            .iter()
            .find(|b| b.segments.iter().any(|s| s.ids.contains(first)))
            .map_or(0, |b| b.depth);
        let mut candidates = Vec::with_capacity(lp.0.len());
        for segment in &lp.0 {
            candidates.push(Candidate {
                start: segment.id().clone(),
                points: samples(&profile, lp, segment.id(), dec)?,
            });
        }
        let points = &candidates[0].points;
        let centre = mean(points);
        let radius = libm::sqrt(
            points
                .iter()
                .map(|p| dot(sub(*p, centre), sub(*p, centre)))
                .sum::<f64>()
                / points.len() as f64,
        );
        // Newell's normal: its direction gives the loop's winding.
        let mut normal = [0.0; 3];
        for (k, p) in points.iter().enumerate() {
            let q = points[(k + 1) % points.len()];
            normal[0] += (p[1] - q[1]) * (p[2] + q[2]);
            normal[1] += (p[2] - q[2]) * (p[0] + q[0]);
            normal[2] += (p[0] - q[0]) * (p[1] + q[1]);
        }
        result.push(LoopSamples {
            depth,
            candidates,
            centre,
            radius,
            normal,
        });
    }
    Ok(result)
}

/// Proposes loft sections through `profiles`, in order: each later
/// section's loops are paired with the first section's by nesting depth and
/// position about the section's middle, and each paired loop starts at the
/// segment whose corresponding points lie closest to the first section's,
/// after both are centred and sized alike. The first section keeps its
/// loops' first segments.
pub fn propose(
    recipe: &Recipe,
    profiles: &[StepId],
    dec: &mut Decider,
) -> Result<LoftProposal, Refusal> {
    if profiles.len() < 2 {
        return Err(Refusal::new(
            "loft.sections",
            "a loft needs at least two sections",
        ));
    }
    let sampled = profiles
        .iter()
        .map(|id| section(recipe, id, dec))
        .collect::<Result<Vec<_>, Refusal>>()?;
    let middle = |loops: &[LoopSamples]| mean(&loops.iter().map(|l| l.centre).collect::<Vec<_>>());
    let first = &sampled[0];
    let first_middle = middle(first);
    let mut sections = vec![LoftSection {
        profile: profiles[0].clone(),
        start: first
            .iter()
            .map(|l| l.candidates[0].start.clone())
            .collect(),
    }];
    let mut reversed = Vec::new();
    for (index, loops) in sampled.iter().enumerate().skip(1) {
        if loops.len() != first.len() {
            return Err(Refusal::new(
                "loft.incompatible-sections",
                format!(
                    "section {} has {} loops where the first has {}",
                    profiles[index],
                    loops.len(),
                    first.len()
                ),
            ));
        }
        let own_middle = middle(loops);
        let mut used = vec![false; loops.len()];
        let mut start = Vec::with_capacity(first.len());
        for (place, reference) in first.iter().enumerate() {
            let offset = sub(reference.centre, first_middle);
            let paired = loops
                .iter()
                .enumerate()
                .filter(|(i, l)| !used[*i] && l.depth == reference.depth)
                .min_by(|(_, a), (_, b)| {
                    let da = sub(sub(a.centre, own_middle), offset);
                    let db = sub(sub(b.centre, own_middle), offset);
                    dot(da, da).total_cmp(&dot(db, db))
                })
                .map(|(i, _)| i)
                .ok_or_else(|| {
                    Refusal::new(
                        "loft.incompatible-nesting",
                        format!(
                            "section {} has no free loop at nesting depth {}",
                            profiles[index], reference.depth
                        ),
                    )
                })?;
            used[paired] = true;
            let target = &loops[paired];
            let scale = |p: V, centre: V, radius: f64| {
                let d = sub(p, centre);
                d.map(|x| x / radius.max(f64::MIN_POSITIVE))
            };
            let base: Vec<V> = reference.candidates[0]
                .points
                .iter()
                .map(|p| scale(*p, reference.centre, reference.radius))
                .collect();
            let cost = |candidate: &Candidate| -> f64 {
                candidate
                    .points
                    .iter()
                    .zip(&base)
                    .map(|(p, b)| {
                        let d = sub(scale(*p, target.centre, target.radius), *b);
                        dot(d, d)
                    })
                    .sum()
            };
            let best = target
                .candidates
                .iter()
                .min_by(|a, b| cost(a).total_cmp(&cost(b)))
                .expect("a nonempty loop");
            start.push(best.start.clone());
            if dot(reference.normal, target.normal) < 0.0 {
                reversed.push((index, place));
            }
        }
        sections.push(LoftSection {
            profile: profiles[index].clone(),
            start,
        });
    }
    Ok(LoftProposal { sections, reversed })
}
