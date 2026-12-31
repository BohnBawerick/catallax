//! A smooth closed body from a cage of flat faces.
//!
//! - [`form_surface`] gives the spline faces in binary64 for drawing and
//!   picking. A caller that moves points of one cage again and again keeps the
//!   [`FormLayout`] and asks it for each picture.
//! - [`form_solid`] gives the checked solid, as the recipe step `form` does
//!   (RECIPE.md section 4.28).

use crate::model_body::{self, Apart, HeldModel, ModelBody};
use crate::{BuildError, EvaluationOutcome, ImportFiles, evaluate_incremental_outcome};
use catallax_import::tolerant::edit::EditSolid;
use catallax_numbers::{Decider, Rational, Real, Refusal};
use catallax_recipe::{Cage, Operation, Origin, Recipe, Role, Step, StepId};
use catallax_shapes::binary64::vector::{cross, dot, length, sub};
use catallax_shapes::form::{
    CageFault, CageMirror, ExactFace, FormCage, FormLayout, FormSurface, named,
};
use catallax_shapes::{
    BSplineCurve, BSplineSurface, Curve, Point3, RationalAtlas, SplineBoundary, SplineSupport,
    Surface,
};
use catallax_topology::Sense;
use catallax_topology::numerical::{
    CopyRule, CopySource, CopyTag, NumericalDefinition, NumericalEdge, NumericalFace,
    NumericalNativeTrim, NumericalOptions, NumericalTrim, NumericalVertex, tolerance,
};
use std::collections::BTreeMap;
use std::sync::Arc;

/// Reads a cage and checks that it is legal.
pub fn form_cage(cage: &Cage) -> Result<FormCage, CageFault> {
    if cage.form != Cage::VERSION {
        return Err(CageFault::written(
            format!(
                "this cage is written in version {} of the format, and version {} is known here",
                cage.form,
                Cage::VERSION
            ),
            [&[], &[]],
        ));
    }
    let [points, faces] = [&cage.point_ids, &cage.face_ids].map(|ids| {
        let mut late: Vec<u64> = ids
            .iter()
            .copied()
            .filter(|id| *id >= cage.next_id)
            .collect();
        late.sort_unstable();
        late
    });
    if !points.is_empty() || !faces.is_empty() {
        let late: Vec<String> = [("point", &points), ("face", &faces)]
            .into_iter()
            .filter(|(_, ids)| !ids.is_empty())
            .map(|(kind, ids)| named(kind, ids))
            .collect();
        return Err(CageFault::written(
            format!(
                "the cage's next number is {}, and {} already have that number or a later one",
                cage.next_id,
                late.join(" and ")
            ),
            [&points, &faces],
        ));
    }
    let mirrors: Vec<CageMirror> = cage
        .mirror
        .iter()
        .map(|mirror| CageMirror {
            axis: mirror.axis as usize,
            pairs: mirror.points.clone(),
        })
        .collect();
    FormCage::new(
        cage.points
            .iter()
            .map(|p| p.0.each_ref().map(|x| x.value().clone()))
            .collect(),
        cage.point_ids.clone(),
        cage.faces.clone(),
        cage.face_ids.clone(),
        &mirrors,
    )
}

/// The spline faces of a cage in binary64, one for each of its faces.
pub fn form_surface(cage: &Cage) -> Result<FormSurface, CageFault> {
    let cage = form_cage(cage)?;
    Ok(drawn(&cage, &FormLayout::new(&cage)))
}

/// Looks for a place where the form runs through itself or folds, and names
/// the two faces. The search is charged to the request, and its allowance and
/// deadline stop it.
pub fn form_crossing(
    cage: &FormCage,
    surface: &FormSurface,
    dec: &mut Decider,
) -> Result<Option<CageFault>, Refusal> {
    debug_assert_eq!(surface.faces.len(), cage.faces().len());
    crossing(cage, &FormLayout::new(cage), dec)
}

fn crossing(
    cage: &FormCage,
    layout: &FormLayout,
    dec: &mut Decider,
) -> Result<Option<CageFault>, Refusal> {
    let Some(found) = catallax_shapes::form::form_crossing(cage, layout, dec)? else {
        return Ok(None);
    };
    let mut faces = found.faces.map(|f| cage.face_ids()[f]).to_vec();
    faces.dedup();
    let place = found.near.map(|x| format!("{x:.3}")).join(", ");
    Ok(Some(CageFault {
        code: "form.crosses-itself",
        detail: match faces[..] {
            [face] => format!("face {face} of the form folds over itself near ({place})"),
            _ => format!(
                "faces {} and {} of the form run through each other near ({place})",
                faces[0], faces[1]
            ),
        },
        points: Vec::new(),
        faces,
    }))
}

fn drawn(cage: &FormCage, layout: &FormLayout) -> FormSurface {
    let points: Vec<[f64; 3]> = cage
        .points()
        .iter()
        .map(|p| p.each_ref().map(|x| x.to_f64_nearest()))
        .collect();
    layout.surface(&points)
}

/// The spline of a face with the proof that it is smooth. What is wrong with
/// one is said of the form's face.
fn support(face: &ExactFace, dec: &mut Decider) -> Result<RationalAtlas, Refusal> {
    proved(face, dec).map_err(|refusal| {
        if refusal.code != "shapes.rational-atlas-unproven" {
            return refusal;
        }
        Refusal::new(
            "form.unproven-face",
            format!(
                "face {} of the form turns too sharply to be shown smooth; move its points further apart",
                face.id
            ),
        )
    })
}

fn proved(face: &ExactFace, dec: &mut Decider) -> Result<RationalAtlas, Refusal> {
    let carrier = BSplineSurface::new(
        [3, 3],
        [face.knots.clone(), face.knots.clone()],
        [face.count, face.count],
        face.controls
            .iter()
            .map(|p| {
                let [x, y, z] = p.clone().map(Real::from);
                Point3::new(x, y, z)
            })
            .collect(),
        vec![Real::one(); face.controls.len()],
        dec,
    )?;
    let [atlas] = <[_; 1]>::try_from(RationalAtlas::partition_with_polynomial_bounds(
        carrier,
        [false, false],
        dec,
    )?)
    .map_err(|_| {
        Refusal::new(
            "form.crosses-itself",
            format!("face {} of the form has a crease inside", face.id),
        )
    })?;
    Ok(atlas)
}

/// The solid of a cage, checked as every body that is not exact is, with the
/// origins of each face.
///
/// The faces are the splines [`FormLayout::exact`] gives, with rational
/// control points. An edge is the boundary of one of its two faces. Each copy
/// is derived, with a bound of zero. The faces are proved not to run into one
/// another, so
/// [`measured_proved_body`](catallax_topology::numerical::measured_proved_body)
/// only applies the tolerance rules and checks the topology.
pub(crate) fn admit(cage: &Cage, step: &StepId, dec: &mut Decider) -> Result<HeldModel, Refusal> {
    let cage = form_cage(cage)?;
    let layout = FormLayout::new(&cage);
    if let Some(fault) = crossing(&cage, &layout, dec)? {
        return Err(fault.into());
    }
    // One for each control point, before they are worked out exactly.
    dec.charge_work(layout.controls_count() as u64)?;
    let exact = layout.exact(&cage);
    let atlases = exact
        .iter()
        .map(|face| support(face, dec))
        .collect::<Result<Vec<_>, _>>()?;
    let vertices: Vec<NumericalVertex> = cage
        .fans()
        .iter()
        .zip(cage.point_ids())
        .map(|(fan, id)| {
            let [f, corner] = fan[0];
            let (n, controls) = (exact[f].count, &exact[f].controls);
            NumericalVertex {
                key: format!("{step}/point/{id}"),
                position: controls[[0, n * (n - 1), n * n - 1, n - 1][corner]].clone(),
            }
        })
        .collect();
    let keys: Vec<String> = exact
        .iter()
        .map(|face| format!("{step}/face/{}", face.id))
        .collect();
    let mut edges = Vec::with_capacity(cage.edges().len());
    let mut uses = vec![[None; 4]; exact.len()];
    for (index, edge) in cage.edges().iter().enumerate() {
        // The face cut into more pieces gives the curve. Sides two and three
        // of a face run against its parameters.
        let owner = usize::from(exact[edge.faces[1]].count > exact[edge.faces[0]].count);
        let (face, side) = (edge.faces[owner], edge.sides[owner]);
        let (boundary, forward) = [
            (SplineBoundary::VMin, true),
            (SplineBoundary::UMax, true),
            (SplineBoundary::VMax, false),
            (SplineBoundary::UMin, false),
        ][side];
        let [a, b] = edge.ends;
        let along_owner = if owner == 0 { [a, b] } else { [b, a] };
        let ends = if forward {
            along_owner
        } else {
            [along_owner[1], along_owner[0]]
        };
        // By the lesser number first, whatever order the cage lists them in.
        let mut beside = edge.faces.map(|f| exact[f].id);
        beside.sort_unstable();
        edges.push(NumericalEdge {
            key: format!("{step}/edge/{}/{}", beside[0], beside[1]),
            curve: Curve::BSpline(BSplineCurve::boundary(atlases[face].source(), boundary)),
            vertices: ends,
            parameters: [Rational::zero(), Rational::one()],
        });
        for k in 0..2 {
            uses[edge.faces[k]][edge.sides[k]] = Some((index, (k == owner) == forward, k == owner));
        }
    }
    let corner = |k: usize| {
        let at = |x: bool| if x { Rational::one() } else { Rational::zero() };
        [at(k == 1 || k == 2), at(k >= 2)]
    };
    let mut faces = Vec::with_capacity(exact.len());
    let mut native = Vec::with_capacity(4 * exact.len());
    let mut origins = BTreeMap::new();
    for ((face, atlas), (key, uses)) in exact.iter().zip(atlases).zip(keys.iter().zip(uses)) {
        let mut row = Vec::with_capacity(4);
        for (side, used) in uses.into_iter().enumerate() {
            let (edge, same, own) = used.expect("every side of a legal cage is an edge");
            let uv = [corner(side), corner((side + 1) % 4)];
            let tag = CopyTag::Derived {
                from: CopySource::Carrier,
                rule: if own {
                    CopyRule::BlendRow
                } else {
                    CopyRule::ExactComposition
                },
                bound: Rational::zero(),
            };
            let [start, end] = if same {
                [&uv[0], &uv[1]]
            } else {
                [&uv[1], &uv[0]]
            };
            let place = |uv: &[Rational; 2]| {
                let [u, v] = uv.clone().map(Real::from);
                Point3::new(u, v, Real::zero())
            };
            native.push(NumericalNativeTrim {
                face: key.clone(),
                boundary: 0,
                use_index: side,
                edge: edges[edge].key.clone(),
                curve: BSplineCurve::new(
                    1,
                    [0, 0, 1, 1].map(Rational::from_i64).to_vec(),
                    vec![place(start), place(end)],
                    vec![Real::one(); 2],
                    dec,
                )?,
                tag: tag.clone(),
            });
            row.push(NumericalTrim {
                edge,
                sense: if same { Sense::Same } else { Sense::Reversed },
                uv,
                tag,
            });
        }
        origins.insert(
            key.clone(),
            vec![Origin {
                step: step.clone(),
                role: Role::Form { face: face.id },
            }],
        );
        faces.push(NumericalFace {
            key: key.clone(),
            surface: Surface::BSpline(SplineSupport::RationalAtlas(atlas)),
            sense: Sense::Same,
            loops: vec![row],
        });
    }
    let positions: Vec<[Rational; 3]> = vertices.iter().map(|v| v.position.clone()).collect();
    let floor = tolerance::BodyFrame::of_points(&positions).floor_mm();
    let options = NumericalOptions {
        tolerance_mm: tolerance::own_fitted(&floor, None).cap_mm,
        vertex_tolerance_mm: None,
    };
    let shell = (0..faces.len()).collect();
    let definition = NumericalDefinition {
        name: step.to_string(),
        vertices,
        edges,
        faces,
    };
    let built = model_body::build(&definition, &native, &vec![vec![shell]], &origins)?;
    let held = built.admit(&definition, floor, options, Apart::Proved, None, dec)?;
    // A wall that thin may be one that a file cannot say. Such a form is
    // refused here, and not when it is saved.
    if thin_walled(&drawn(&cage, &layout)) {
        EditSolid::of_model(&held.model, held.body, dec)?.publish(dec)?;
    }
    Ok(held)
}

/// The mean wall of a form, as a share of the diagonal of its box, under which
/// its file is written and opened before the form is kept. A dome 100 mm wide
/// with a wall of 0.0002 mm was already one that did not open.
const THIN_WALL: f64 = 1e-5;

/// Whether the form's mean wall, twice its volume over its area, is under
/// [`THIN_WALL`].
fn thin_walled(surface: &FormSurface) -> bool {
    const STEPS: usize = 8;
    let grids: Vec<Vec<[f64; 3]>> = surface
        .faces
        .iter()
        .map(|face| face.grid(STEPS).into_iter().map(|(p, _)| p).collect())
        .collect();
    let [mut low, mut high] = [[f64::INFINITY; 3], [f64::NEG_INFINITY; 3]];
    for p in grids.iter().flatten() {
        low = std::array::from_fn(|i| low[i].min(p[i]));
        high = std::array::from_fn(|i| high[i].max(p[i]));
    }
    // From the middle, so that a far origin costs no digits.
    let middle: [f64; 3] = std::array::from_fn(|i| 0.5 * (low[i] + high[i]));
    let (mut six_volumes, mut two_areas) = (0.0, 0.0);
    for grid in &grids {
        for i in 0..STEPS {
            for j in 0..STEPS {
                let at = |i: usize, j: usize| sub(grid[i * (STEPS + 1) + j], middle);
                let [a, b, c, d] = [at(i, j), at(i + 1, j), at(i + 1, j + 1), at(i, j + 1)];
                for [a, b, c] in [[a, b, c], [a, c, d]] {
                    six_volumes += dot(a, cross(b, c));
                    two_areas += length(cross(sub(b, a), sub(c, a)));
                }
            }
        }
    }
    let wall = 2.0 * (six_volumes.abs() / 6.0) / (two_areas / 2.0);
    wall < THIN_WALL * length(sub(high, low))
}

/// The checked solid of a cage: the result of a recipe with this one step.
pub fn form_solid(cage: &Cage, dec: &mut Decider) -> Result<Arc<ModelBody>, BuildError> {
    let id = StepId::new("form").expect("a plain step name");
    let recipe = Recipe {
        format: catallax_recipe::FORMAT_V6.into(),
        name: "form".into(),
        description: String::new(),
        steps: vec![Step {
            id: id.clone(),
            op: Operation::Form { cage: cage.clone() },
        }],
        result: id,
        materials: Vec::new(),
    };
    match evaluate_incremental_outcome(&recipe, None, &ImportFiles::new(), dec)? {
        EvaluationOutcome::Model(form) => Ok(form),
        EvaluationOutcome::Numerical(_) => unreachable!("a form is a body of the model"),
        EvaluationOutcome::Exact(_) => unreachable!("a form is admitted within a tolerance"),
        EvaluationOutcome::Tolerant(_) => unreachable!("nothing was cut from the form"),
    }
}
