//! A smooth closed body from a cage of flat faces.
//!
//! [`form_surface`] gives the spline faces in binary64 for drawing and
//! picking. A caller that moves points of one cage again and again keeps the
//! [`FormLayout`] and asks it for each picture.

use crate::extrude;
use catallax_numbers::{Decider, MarkLog, Rational, Real, Refusal};
use catallax_recipe::{Cage, Origin, Role, StepId};
use catallax_shapes::form::{
    CageFault, CageMirror, ExactFace, FormCage, FormLayout, FormSurface, skin_crossing,
};
use catallax_shapes::{
    BSplineCurve, BSplineSurface, Curve, Point3, PointDef, RationalAtlas, SplineBoundary,
    SplineSupport, Surface,
};
use catallax_topology::{Body, BodyId, BodyKind, Edge, EdgeId, Lump, Model, Sense, Shell, Vertex};

/// Reads a cage and checks that it is legal.
pub fn form_cage(cage: &Cage) -> Result<FormCage, CageFault> {
    let written = |detail: String| CageFault {
        code: "form.cage",
        detail,
        points: Vec::new(),
        faces: Vec::new(),
    };
    if cage.form != Cage::VERSION {
        return Err(written(format!(
            "this cage is written in version {} of the format, and version {} is known here",
            cage.form,
            Cage::VERSION
        )));
    }
    if cage
        .point_ids
        .iter()
        .chain(&cage.face_ids)
        .any(|id| *id >= cage.next_id)
    {
        return Err(written(
            "the cage's next number is one that is already in use".into(),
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
/// the two faces.
pub fn form_crossing(cage: &FormCage, surface: &FormSurface) -> Option<CageFault> {
    let found = skin_crossing(&surface.faces, cage.faces(), cage.edges())?;
    let mut faces = found.faces.map(|f| cage.face_ids()[f]).to_vec();
    faces.dedup();
    let place = found.near.map(|x| format!("{x:.3}")).join(", ");
    Some(CageFault {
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
    })
}

fn drawn(cage: &FormCage, layout: &FormLayout) -> FormSurface {
    let points: Vec<[f64; 3]> = cage
        .points()
        .iter()
        .map(|p| p.each_ref().map(|x| x.to_f64_nearest()))
        .collect();
    layout.surface(&points)
}

fn support(face: &ExactFace, dec: &mut Decider) -> Result<RationalAtlas, Refusal> {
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

/// Builds the solid of a cage. Every face is the exact spline of its cage
/// face, and every edge is a boundary of one of its two faces, which both have
/// exactly.
pub(crate) fn build(
    model: &mut Model,
    cage: &Cage,
    step: &StepId,
    dec: &mut Decider,
) -> Result<(BodyId, Rational), Refusal> {
    let cage = form_cage(cage)?;
    let layout = FormLayout::new(&cage);
    if let Some(fault) = form_crossing(&cage, &drawn(&cage, &layout)) {
        return Err(fault.into());
    }
    let faces = layout.exact(&cage);
    let atlases = faces
        .iter()
        .map(|face| support(face, dec))
        .collect::<Result<Vec<_>, _>>()?;
    // A spline stays among its control points.
    let radius = faces
        .iter()
        .flat_map(|face| &face.controls)
        .map(|p| p[0].abs() + p[1].abs() + p[2].abs())
        .max()
        .expect("a cage has faces");
    let corner = |face: &ExactFace, corner: usize| {
        let n = face.count;
        &face.controls[[0, n * (n - 1), n * n - 1, n - 1][corner]]
    };
    let vertices: Vec<_> = cage
        .fans()
        .iter()
        .map(|fan| {
            let [f, c] = fan[0];
            let [x, y, z] = corner(&faces[f], c).clone().map(Real::from);
            let point = model
                .geom_mut()
                .add_point(PointDef::Explicit(Point3::new(x, y, z)));
            model.add_vertex(Vertex {
                point,
                tolerance: None,
            })
        })
        .collect();
    let mut paths = vec![[None; 4]; faces.len()];
    for edge in cage.edges() {
        // The curve is the first face's own boundary. Two sides of a face run
        // against its parameters.
        let [side, other] = edge.sides;
        let (boundary, forward) = [
            (SplineBoundary::VMin, true),
            (SplineBoundary::UMax, true),
            (SplineBoundary::VMax, false),
            (SplineBoundary::UMin, false),
        ][side];
        let curve = BSplineCurve::boundary(atlases[edge.faces[0]].source(), boundary);
        let curve = model.geom_mut().add_curve(Curve::BSpline(curve));
        let [from, to] = if forward {
            edge.ends
        } else {
            [edge.ends[1], edge.ends[0]]
        };
        let id: EdgeId = model.add_edge(Edge {
            curve,
            sense: Sense::Same,
            start: Some(vertices[from]),
            end: Some(vertices[to]),
            tolerance: None,
        });
        let own = if forward {
            Sense::Same
        } else {
            Sense::Reversed
        };
        paths[edge.faces[0]][side] = Some((id, own));
        paths[edge.faces[1]][other] = Some((id, extrude::reverse(own)));
    }
    let faces = faces
        .iter()
        .zip(atlases)
        .zip(paths)
        .map(|((face, atlas), path)| {
            extrude::face(
                model,
                Surface::BSpline(SplineSupport::RationalAtlas(atlas)),
                Sense::Same,
                vec![
                    path.map(|side| side.expect("every side is an edge"))
                        .to_vec(),
                ],
                None,
                vec![Origin {
                    step: step.clone(),
                    role: Role::Form { face: face.id },
                }],
            )
        })
        .collect();
    let shell = model.add_shell(Shell { faces });
    let lump = model.add_lump(Lump {
        shells: vec![shell],
    });
    let body = model.add_body(Body {
        kind: BodyKind::Solid,
        lumps: vec![lump],
        wires: Vec::new(),
        marks: MarkLog::new(),
    });
    Ok((body, radius))
}
