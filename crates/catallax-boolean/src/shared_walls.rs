//! One carrier for the walls of two bodies that stand on one curve.
//!
//! A spline wall is finite, so two walls over stretches of one curve, or over
//! one curve at different heights, are different surfaces that share a patch.
//! Every later step compares carriers whole. Before a Boolean or an imprint
//! each such group is therefore written on one wall that holds them all. Only
//! the carriers change: a face keeps its corners, its sides and its names.

use catallax_intersect::{WallChange, wall_change};
use catallax_numbers::{Decider, Rational, Real, Refusal, Sign};
use catallax_shapes::{
    BSplineCurve, BezierExtrusion, Curve, CurveId, RPoint3, SplineSupport, Surface, SurfaceId,
};
use catallax_topology::{BodyId, EdgeId, FaceId, Loop, Model, substituted_body};
use std::collections::BTreeMap;

/// The operands of a Boolean on common carriers.
pub(crate) struct Shared {
    pub bodies: [BodyId; 2],
    /// Each copied face and edge, with its source.
    pub faces: BTreeMap<FaceId, FaceId>,
    pub edges: BTreeMap<EdgeId, EdgeId>,
}

struct Wall {
    surface: SurfaceId,
    support: BezierExtrusion,
    body: usize,
    lo: [f64; 3],
    hi: [f64; 3],
}

fn walls(model: &Model, bodies: [BodyId; 2]) -> Vec<Wall> {
    let mut found: BTreeMap<(usize, SurfaceId), Wall> = BTreeMap::new();
    for (body, id) in bodies.into_iter().enumerate() {
        for face in model.faces_of_body(id) {
            let surface = model.face(face).surface;
            let Surface::BSpline(SplineSupport::BezierExtrusion(support)) =
                model.geom().surface(surface)
            else {
                continue;
            };
            found.entry((body, surface)).or_insert_with(|| {
                let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
                for p in support.controls() {
                    for p in [p.clone(), p.plus(support.direction())] {
                        for (axis, value) in [&p.x, &p.y, &p.z].into_iter().enumerate() {
                            lo[axis] = lo[axis].min(value.approx().lo());
                            hi[axis] = hi[axis].max(value.approx().hi());
                        }
                    }
                }
                Wall {
                    surface,
                    support: support.clone(),
                    body,
                    lo,
                    hi,
                }
            });
        }
    }
    found.into_values().collect()
}

/// The unit interval of a wall in the coordinates of the wall it changes from.
fn held([rate, start]: &[Rational; 2]) -> [Rational; 2] {
    let at = |t: &Rational| &(t - start) / rate;
    let (a, b) = (at(&Rational::zero()), at(&Rational::one()));
    if a <= b { [a, b] } else { [b, a] }
}

/// The common wall of a group, in the coordinates of its first member, or
/// `None` where no one wall is proved to hold them all.
fn common(
    root: &BezierExtrusion,
    changes: &[WallChange],
    dec: &mut Decider,
) -> Option<[BezierExtrusion; 2]> {
    let unit = || [Rational::zero(), Rational::one()];
    let (mut along, mut up) = (unit(), unit());
    for change in changes {
        for (range, change) in [(&mut along, &change.along), (&mut up, &change.up)] {
            let [lo, hi] = held(change);
            range[0] = range[0].clone().min(lo);
            range[1] = range[1].clone().max(hi);
        }
    }
    let direction = root.direction().as_rational()?;
    let controls: Vec<[Rational; 3]> = root
        .controls()
        .iter()
        .map(|p| p.as_rational().map(|p| [p.x, p.y, p.z]))
        .collect::<Option<_>>()?;
    let profile = catallax_shapes::restricted_controls(&controls, &along[0], &along[1]);
    let rise = direction.scaled(&(&up[1] - &up[0]));
    let mut wall = |level: &Rational, rise| {
        let controls = profile
            .iter()
            .cloned()
            .map(|[x, y, z]| RPoint3::new(x, y, z).plus(&direction.scaled(level)))
            .collect();
        BezierExtrusion::new(controls, rise, dec).ok()
    };
    // The same wall with its normal on either side.
    Some([
        wall(&up[0], rise.clone())?,
        wall(&up[1], rise.scaled(&-Rational::one()))?,
    ])
}

/// A rail on its wall's new carrier: the carrier's section at the rail's height
/// that runs the rail's way. The two profiles run the same way or against each
/// other.
fn rail(
    model: &mut Model,
    curve: CurveId,
    (old, new): (&BezierExtrusion, &BezierExtrusion),
    same_way: bool,
    dec: &mut Decider,
) -> Result<Option<CurveId>, Refusal> {
    let Curve::BSpline(section) = model.geom().curve(curve) else {
        return Ok(None);
    };
    let Some((height, forward)) = old.section_parameter(section, dec)? else {
        return Ok(None);
    };
    let base = old.controls()[0]
        .plus(&old.direction().scaled(&height))
        .minus(&new.controls()[0]);
    let up = new.direction();
    let offset = up.scaled(&(&base.dot(up) / &up.norm_squared()));
    let mut controls: Vec<_> = new.controls().iter().map(|p| p.plus(&offset)).collect();
    if forward != same_way {
        controls.reverse();
    }
    let lower = new.lower_edge();
    let section = BSplineCurve::new(
        lower.degree(),
        lower.knots().to_vec(),
        controls,
        vec![Real::one(); lower.control_count()],
        dec,
    )?;
    Ok(Some(model.geom_mut().add_curve(Curve::BSpline(section))))
}

/// Writes both bodies' walls on common carriers. `None` where no two walls of
/// the two bodies run along one curve and meet.
pub(crate) fn share(
    model: &mut Model,
    bodies: [BodyId; 2],
    dec: &mut Decider,
) -> Result<Option<Shared>, Refusal> {
    let walls = walls(model, bodies);
    let mut parents: Vec<usize> = (0..walls.len()).collect();
    fn root(parents: &mut [usize], mut i: usize) -> usize {
        while parents[i] != i {
            parents[i] = parents[parents[i]];
            i = parents[i];
        }
        i
    }
    let mut any = false;
    for i in 0..walls.len() {
        for j in i + 1..walls.len() {
            let (a, b) = (&walls[i], &walls[j]);
            if a.body == b.body || (0..3).any(|k| a.hi[k] < b.lo[k] || b.hi[k] < a.lo[k]) {
                continue;
            }
            let Some(change) = wall_change(&a.support, &b.support, dec)? else {
                continue;
            };
            let (along, up) = (held(&change.along), held(&change.up));
            let (zero, one) = (Rational::zero(), Rational::one());
            let same = along == [zero.clone(), one.clone()] && up == along;
            // A stretch in common, at a height that both walls reach.
            if along[0] < one && zero < along[1] && up[0] <= one && zero <= up[1] {
                let (a, b) = (root(&mut parents, i), root(&mut parents, j));
                parents[a.max(b)] = a.min(b);
                any |= !same;
            }
        }
    }
    if !any {
        return Ok(None);
    }
    let mut groups: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for i in 0..walls.len() {
        groups.entry(root(&mut parents, i)).or_default().push(i);
    }
    let mut surfaces: [BTreeMap<SurfaceId, SurfaceId>; 2] = Default::default();
    let mut curves: [BTreeMap<CurveId, CurveId>; 2] = Default::default();
    for (first, members) in groups.into_iter().filter(|(_, members)| members.len() > 1) {
        let support = &walls[first].support;
        let changes = members
            .iter()
            .map(|i| wall_change(support, &walls[*i].support, dec))
            .collect::<Result<Option<Vec<_>>, _>>()?;
        let Some(changes) = changes else { continue };
        let Some(carriers) = common(support, &changes, dec) else {
            continue;
        };
        let ids = carriers.clone().map(|carrier| {
            model
                .geom_mut()
                .add_surface(Surface::BSpline(SplineSupport::BezierExtrusion(carrier)))
        });
        for (&member, change) in members.iter().zip(&changes) {
            let wall = &walls[member];
            let ahead = change.along[0].sign() == Sign::Positive;
            let side = usize::from(ahead != (change.up[0].sign() == Sign::Positive));
            surfaces[wall.body].insert(wall.surface, ids[side]);
            for face in model.faces_of_body(bodies[wall.body]) {
                if model.face(face).surface != wall.surface {
                    continue;
                }
                for curve in boundary(model, face) {
                    if !curves[wall.body].contains_key(&curve)
                        && let Some(new) =
                            rail(model, curve, (&wall.support, &carriers[side]), ahead, dec)?
                    {
                        curves[wall.body].insert(curve, new);
                    }
                }
            }
        }
    }
    if surfaces.iter().all(BTreeMap::is_empty) {
        return Ok(None);
    }
    let mut shared = Shared {
        bodies,
        faces: BTreeMap::new(),
        edges: BTreeMap::new(),
    };
    for (body, (surfaces, curves)) in surfaces.into_iter().zip(curves).enumerate() {
        if surfaces.is_empty() {
            continue;
        }
        let source = bodies[body];
        let copy = substituted_body(model, source, surfaces, curves, BTreeMap::new());
        shared.bodies[body] = copy;
        // A copy keeps the order of its source.
        let (new, old) = (model.faces_of_body(copy), model.faces_of_body(source));
        shared.faces.extend(new.into_iter().zip(old));
        let (new, old) = (model.edges_of_body(copy), model.edges_of_body(source));
        shared.edges.extend(new.into_iter().zip(old));
    }
    Ok(Some(shared))
}

fn boundary(model: &Model, face: FaceId) -> Vec<CurveId> {
    let mut found = Vec::new();
    for lp in &model.face(face).loops {
        if let Loop::Coedges(coedges) = model.loop_(*lp) {
            for coedge in coedges {
                let curve = model.edge(model.coedge(*coedge).edge).curve;
                if !found.contains(&curve) {
                    found.push(curve);
                }
            }
        }
    }
    found
}
