//! The structural checks: everything about a recipe that needs no geometry.

use std::collections::{BTreeMap, BTreeSet};

use catallax_numbers::Sign;

use crate::ids::{ElementId, StepId};
use crate::names::{
    EdgeName, EdgeRef, EdgeSelection, FaceRef, HolePart, Origin, OriginPattern, Role, VertexName,
};
use crate::operation::{
    FilletOverflow, Grade, HoleDepth, HoleHead, HoleTip, Operation, PathSegment, RadiusLaw,
    SweepOrientation, ValueKind,
};
use crate::recipe::{FORMAT, FORMAT_V4, FORMAT_V5, FORMAT_V6, Recipe, RecipeError};

mod path;

pub(crate) fn check(recipe: &Recipe) -> Result<(), RecipeError> {
    if !matches!(
        recipe.format.as_str(),
        FORMAT | FORMAT_V4 | FORMAT_V5 | FORMAT_V6
    ) {
        return Err(RecipeError::Format {
            found: recipe.format.clone(),
        });
    }
    let before_v5 = matches!(recipe.format.as_str(), FORMAT | FORMAT_V4);
    let mut index = BTreeMap::new();
    for (i, step) in recipe.steps.iter().enumerate() {
        if recipe.format != FORMAT_V6 && matches!(&step.op, Operation::ExtrudeFrom { .. }) {
            return Err(RecipeError::Parse {
                message: "extrude_from requires catallax-recipe/6".into(),
            });
        }
        if recipe.format != FORMAT_V6
            && matches!(
                &step.op,
                Operation::Imprint { .. } | Operation::Split { .. }
            )
        {
            return Err(RecipeError::Parse {
                message: "imprint and split require catallax-recipe/6".into(),
            });
        }
        if recipe.format != FORMAT_V6 && matches!(&step.op, Operation::Form { .. }) {
            return Err(RecipeError::Parse {
                message: "form requires catallax-recipe/6".into(),
            });
        }
        if recipe.format != FORMAT_V6 && matches!(&step.op, Operation::OffsetPath { .. }) {
            return Err(RecipeError::Parse {
                message: "offset_path requires catallax-recipe/6".into(),
            });
        }
        if recipe.format != FORMAT_V6
            && matches!(
                &step.op,
                Operation::Sweep {
                    orientation: SweepOrientation::Screw,
                    ..
                }
            )
        {
            return Err(RecipeError::Parse {
                message: "screw sweeps require catallax-recipe/6".into(),
            });
        }
        if recipe.format == FORMAT
            && matches!(
                &step.op,
                Operation::ExtrudeThrough { side: Some(_), .. }
                    | Operation::ExtrudeTo { .. }
                    | Operation::ExtrudeNext { .. }
            )
        {
            return Err(RecipeError::Parse {
                message: "extrusion end conditions require catallax-recipe/4".into(),
            });
        }
        if before_v5 && matches!(&step.op, Operation::FilletVariable { .. }) {
            return Err(RecipeError::Parse {
                message: "variable-radius fillets require catallax-recipe/5".into(),
            });
        }
        if before_v5 && matches!(&step.op, Operation::Twist { .. } | Operation::Bend { .. }) {
            return Err(RecipeError::Parse {
                message: "bend and twist require catallax-recipe/5".into(),
            });
        }
        if before_v5
            && matches!(
                &step.op,
                Operation::MeshBoolean { .. } | Operation::MeshDecimate { .. }
            )
        {
            return Err(RecipeError::Parse {
                message: "mesh Booleans and decimation require catallax-recipe/5".into(),
            });
        }
        if before_v5 && matches!(&step.op, Operation::FilletG2 { .. }) {
            return Err(RecipeError::Parse {
                message: "curvature-continuous fillets require catallax-recipe/5".into(),
            });
        }
        if let Operation::Fillet {
            corner,
            setback,
            fit,
            ..
        } = &step.op
        {
            let curvature = matches!(corner, Some(crate::FilletCorner::Curvature));
            if fit.is_some() && !curvature {
                return Err(RecipeError::Parse {
                    message: "a fillet's transition fit needs a curvature corner".into(),
                });
            }
            if before_v5 && curvature {
                return Err(RecipeError::Parse {
                    message: "curvature-continuous fillet corners require catallax-recipe/5".into(),
                });
            }
            if let Some(setback) = setback
                && (!curvature || setback.value().sign() != catallax_numbers::Sign::Positive)
            {
                return Err(RecipeError::Parse {
                    message:
                        "a fillet's corner setback must be positive and needs a curvature corner"
                            .into(),
                });
            }
        }
        if before_v5
            && matches!(
                &step.op,
                Operation::ShellGraded { .. } | Operation::ThickenGraded { .. }
            )
        {
            return Err(RecipeError::Parse {
                message: "graded walls require catallax-recipe/5".into(),
            });
        }
        if before_v5 && face_refs(&step.op).iter().any(|r| r.face.is_none()) {
            return Err(RecipeError::Parse {
                message: "face references without `face` require catallax-recipe/5".into(),
            });
        }
        if recipe.format == FORMAT
            && matches!(&step.op, Operation::Path { segments, .. }
                if segments.iter().any(|s| s.corner_axis().is_some()))
        {
            return Err(RecipeError::Parse {
                message: "path corner axes require catallax-recipe/4".into(),
            });
        }
        if recipe.format == FORMAT
            && matches!(&step.op, Operation::Path { segments, .. }
                if segments.iter().any(|s| matches!(s, crate::PathSegment::Spline { .. })))
        {
            return Err(RecipeError::Parse {
                message: "spline paths require catallax-recipe/4".into(),
            });
        }
        if recipe.format == FORMAT
            && matches!(
                &step.op,
                Operation::Fillet {
                    overflow: Some(_),
                    ..
                } | Operation::Fillet {
                    corner: Some(_),
                    ..
                }
            )
        {
            return Err(RecipeError::Parse {
                message: "fillet continuation policies require catallax-recipe/4".into(),
            });
        }
        if recipe.format == FORMAT && matches!(&step.op, Operation::ScanImport { .. }) {
            return Err(RecipeError::Parse {
                message: "scan_import requires catallax-recipe/4".into(),
            });
        }
        if index.contains_key(&step.id) {
            return Err(RecipeError::DuplicateStep {
                step: step.id.clone(),
            });
        }
        let ctx = Ctx {
            recipe,
            index: &index,
            step: &step.id,
        };
        ctx.inputs(&step.op)?;
        ctx.elements(&step.op)?;
        ctx.rules(&step.op)?;
        for pattern in patterns(&step.op) {
            ctx.pattern(pattern)?;
        }
        index.insert(&step.id, i);
    }
    match index.get(&recipe.result) {
        Some(&i) if recipe.steps[i].op.kind() == ValueKind::Body => {}
        _ => {
            return Err(RecipeError::Result {
                result: recipe.result.clone(),
            });
        }
    }
    let mut region_ids = BTreeSet::new();
    for entry in &recipe.materials {
        if entry.material.trim().is_empty() {
            return Err(RecipeError::Parse {
                message: format!("material region {}: material must not be empty", entry.id),
            });
        }
        if !region_ids.insert(&entry.id) {
            return Err(RecipeError::DuplicateElement {
                step: recipe.result.clone(),
                element: entry.id.clone(),
            });
        }
        let Some(&i) = index.get(&entry.region) else {
            return Err(RecipeError::UnknownInput {
                step: recipe.result.clone(),
                input: entry.region.clone(),
            });
        };
        let found = recipe.steps[i].op.kind();
        if found != ValueKind::Body {
            return Err(RecipeError::WrongInput {
                step: recipe.result.clone(),
                input: entry.region.clone(),
                expected: ValueKind::Body,
                found,
            });
        }
    }
    Ok(())
}

fn zero_vector(vector: &crate::Vector3) -> bool {
    vector.0.iter().all(|component| component.value().is_zero())
}

/// Every face reference, including references nested in field grading.
fn face_refs(op: &Operation) -> &[FaceRef] {
    match op {
        Operation::ExtrudeTo { limit, .. } | Operation::ExtrudeFrom { start: limit, .. } => {
            std::slice::from_ref(limit)
        }
        Operation::Shell { open, .. } | Operation::ShellGraded { open, .. } => open,
        Operation::Thicken { faces, .. }
        | Operation::ThickenGraded { faces, .. }
        | Operation::Draft { faces, .. }
        | Operation::Imprint { faces, .. } => faces,
        Operation::Lattice { radius, .. } | Operation::Gyroid { level: radius, .. } => match radius
        {
            Grade::Distance { faces, .. } => faces,
            _ => &[],
        },
        _ => &[],
    }
}

/// Every origin pattern a step's references use.
fn patterns(op: &Operation) -> Vec<&OriginPattern> {
    fn face(r: &FaceRef) -> impl Iterator<Item = &OriginPattern> {
        r.face.iter().chain(&r.touching)
    }
    fn edge(r: &EdgeRef) -> impl Iterator<Item = &OriginPattern> {
        r.between.iter().chain(&r.touching)
    }
    fn grade(g: &Grade) -> Vec<&OriginPattern> {
        match g {
            Grade::Distance { faces, .. } => faces.iter().flat_map(face).collect(),
            Grade::Constant(_)
            | Grade::Linear { .. }
            | Grade::Point { .. }
            | Grade::Radial { .. } => vec![],
        }
    }
    match op {
        Operation::ExtrudeTo { limit, .. } | Operation::ExtrudeFrom { start: limit, .. } => {
            face(limit).collect()
        }
        Operation::ExtrudeOnFace { face, .. } | Operation::Wrap { face, .. } => vec![face],
        Operation::Fillet {
            edges, overflow, ..
        } => {
            let mut found: Vec<_> = match edges {
                EdgeSelection::Refs(refs) => refs.iter().flat_map(edge).collect(),
                EdgeSelection::All => vec![],
            };
            if let Some(FilletOverflow::KeepNeighbours(limits)) = overflow {
                found.extend(limits.iter().flat_map(|limit| edge(&limit.edge)));
            }
            found
        }
        Operation::Chamfer {
            edges: EdgeSelection::Refs(refs),
            ..
        }
        | Operation::FilletG2 {
            edges: EdgeSelection::Refs(refs),
            ..
        } => refs.iter().flat_map(edge).collect(),
        Operation::FilletVariable { edges, .. } => {
            edges.iter().flat_map(|law| edge(&law.edge)).collect()
        }
        Operation::Shell { open: faces, .. }
        | Operation::Thicken { faces, .. }
        | Operation::Draft { faces, .. }
        | Operation::Imprint { faces, .. } => faces.iter().flat_map(face).collect(),
        Operation::ShellGraded {
            open: faces,
            thickness,
            ..
        }
        | Operation::ThickenGraded {
            faces, thickness, ..
        } => faces
            .iter()
            .flat_map(face)
            .chain(grade(thickness))
            .collect(),
        Operation::Lattice { radius: g, .. } | Operation::Gyroid { level: g, .. } => grade(g),
        _ => vec![],
    }
}

/// True when the operation makes faces of its own or carries faces of its inputs into
/// faces it names. A boolean, a draft, a bend, a twist and the mesh Boolean
/// and decimation keep their inputs' names and make none.
fn makes_faces(op: &Operation) -> bool {
    !matches!(
        op,
        Operation::Sketch { .. }
            | Operation::Path { .. }
            | Operation::OffsetPath { .. }
            | Operation::Boolean { .. }
            | Operation::Imprint { .. }
            | Operation::Draft { .. }
            | Operation::Twist { .. }
            | Operation::Bend { .. }
            | Operation::MeshBoolean { .. }
            | Operation::MeshDecimate { .. }
    )
}

struct Ctx<'r> {
    recipe: &'r Recipe,
    /// The steps before the one being checked, by id.
    index: &'r BTreeMap<&'r StepId, usize>,
    /// The step being checked.
    step: &'r StepId,
}

impl Ctx<'_> {
    fn inputs(&self, op: &Operation) -> Result<(), RecipeError> {
        for (input, expected) in op.inputs() {
            let Some(&i) = self.index.get(input) else {
                return Err(RecipeError::UnknownInput {
                    step: self.step.clone(),
                    input: input.clone(),
                });
            };
            let found = self.recipe.steps[i].op.kind();
            if found != expected {
                return Err(RecipeError::WrongInput {
                    step: self.step.clone(),
                    input: input.clone(),
                    expected,
                    found,
                });
            }
        }
        Ok(())
    }

    fn elements(&self, op: &Operation) -> Result<(), RecipeError> {
        let mut seen = BTreeSet::new();
        for element in op.elements() {
            if !seen.insert(element) {
                return Err(RecipeError::DuplicateElement {
                    step: self.step.clone(),
                    element: element.clone(),
                });
            }
        }
        Ok(())
    }

    /// Rules particular to one operation.
    fn rules(&self, op: &Operation) -> Result<(), RecipeError> {
        match op {
            Operation::MeshBoolean { .. } | Operation::MeshDecimate { .. } => {
                // Mesh operations read exact triangles, which only mesh steps hold.
                for (input, _) in op.inputs() {
                    let source = &self.recipe.steps[self.index[input]].op;
                    if !matches!(
                        source,
                        Operation::ImportMesh { .. }
                            | Operation::MeshBoolean { .. }
                            | Operation::MeshDecimate { .. }
                    ) {
                        return Err(RecipeError::Parse {
                            message: format!(
                                "step {}: {} reads closed triangle meshes, made by import_mesh, \
                                 mesh_boolean or mesh_decimate; {input} is {}",
                                self.step,
                                op.name(),
                                source.name()
                            ),
                        });
                    }
                }
                if let Operation::MeshDecimate { triangles: 0, .. } = op {
                    return Err(RecipeError::Parse {
                        message: format!(
                            "step {}: mesh_decimate needs a positive triangle count",
                            self.step
                        ),
                    });
                }
                Ok(())
            }
            Operation::Path { start, segments } => path::check(self.step, start, segments),
            Operation::OffsetPath {
                direction,
                distance,
                tolerance,
                ..
            } => {
                let invalid = |detail: &str| RecipeError::Parse {
                    message: format!("step {}: {detail}", self.step),
                };
                if direction.0.iter().all(|c| c.value().is_zero()) {
                    return Err(invalid("an offset direction must be nonzero"));
                }
                if distance.value().is_zero() {
                    return Err(invalid("an offset distance must be nonzero"));
                }
                if let Some(tolerance) = tolerance
                    && (tolerance.value().sign() != Sign::Positive
                        || tolerance.value() >= &distance.value().abs())
                {
                    return Err(invalid(
                        "an offset tolerance must be positive and less than the distance",
                    ));
                }
                Ok(())
            }
            Operation::Fillet {
                overflow: Some(FilletOverflow::KeepNeighbours(limits)),
                ..
            } => {
                for limit in limits {
                    self.vertex(&limit.at, usize::MAX)?;
                    if limit.setback.value().sign() != catallax_numbers::Sign::Positive {
                        return Err(RecipeError::Parse {
                            message: "fillet setbacks must be positive".into(),
                        });
                    }
                }
                Ok(())
            }
            Operation::FilletVariable { edges, .. } => {
                let invalid = |detail: &str| RecipeError::Parse {
                    message: format!("step {}: {detail}", self.step),
                };
                if edges.is_empty() {
                    return Err(invalid("a variable fillet needs at least one edge law"));
                }
                for (i, law) in edges.iter().enumerate() {
                    self.vertex(&law.from, usize::MAX)?;
                    if edges[..i].iter().any(|other| other.edge == law.edge) {
                        return Err(invalid(
                            "a variable fillet lists the same edge reference twice",
                        ));
                    }
                    match &law.radius {
                        RadiusLaw::Linear { start, end } => {
                            let a = start.value().sign();
                            let b = end.value().sign();
                            if a == Sign::Negative
                                || b == Sign::Negative
                                || a == Sign::Zero && b == Sign::Zero
                            {
                                return Err(invalid(
                                    "linear fillet radii must be non-negative and not both zero",
                                ));
                            }
                        }
                    }
                }
                Ok(())
            }
            Operation::FilletG2 {
                radius, fullness, ..
            } => {
                let invalid = |detail: &str| RecipeError::Parse {
                    message: format!("step {}: {detail}", self.step),
                };
                if radius.value().sign() != Sign::Positive {
                    return Err(invalid(
                        "a curvature-continuous fillet radius must be positive",
                    ));
                }

                // Past 5/4 the section's middle controls can pass the edge
                // when the faces are nearly flat (RECIPE.md section 4.5.3).
                if let Some(fullness) = fullness
                    && (fullness.value().sign() != Sign::Positive
                        || fullness.value()
                            > &catallax_numbers::Rational::from_ratio(5, 4).unwrap())
                {
                    return Err(invalid(
                        "a curvature-continuous fillet fullness must be positive and at most 5/4",
                    ));
                }
                Ok(())
            }
            Operation::Wrap { mode, height, .. } => {
                let invalid = |detail: &str| RecipeError::Parse {
                    message: format!("step {}: {detail}", self.step),
                };
                match (mode, height) {
                    (crate::operation::WrapMode::Scribe, None) => Ok(()),
                    (crate::operation::WrapMode::Scribe, Some(_)) => {
                        Err(invalid("a scribed wrap takes no height"))
                    }
                    (_, Some(height)) if height.value().sign() == Sign::Positive => Ok(()),
                    _ => Err(invalid(
                        "an embossed or debossed wrap needs a positive height",
                    )),
                }
            }
            Operation::Fill {
                boundary,
                body,
                face,
            } => {
                let bad = |message: &str| RecipeError::Parse {
                    message: format!("step {}: {message}", self.step),
                };
                match (boundary, body, face) {
                    (Some(boundary), None, None) => {
                        let Operation::Path { start, segments } = self.op(boundary) else {
                            return Err(bad("a fill boundary must be a path step"));
                        };
                        if segments.len() < 3 {
                            return Err(bad("a fill boundary needs at least three segments"));
                        }
                        let end = match segments.last().expect("three segments") {
                            PathSegment::Line { to, .. } | PathSegment::Arc { to, .. } => to,
                            _ => {
                                return Err(bad(
                                    "a fill boundary is made of line and arc segments",
                                ));
                            }
                        };
                        if segments.iter().any(|s| {
                            !matches!(s, PathSegment::Line { .. } | PathSegment::Arc { .. })
                        }) {
                            return Err(bad("a fill boundary is made of line and arc segments"));
                        }
                        if end != start {
                            return Err(bad("a fill boundary must end where it starts"));
                        }
                        Ok(())
                    }
                    (None, Some(_), Some(_)) => Ok(()),
                    _ => Err(bad(
                        "a fill takes either a boundary path, or a body and one of its faces",
                    )),
                }
            }
            Operation::Loft {
                sections, rails, ..
            } => {
                if !rails.is_empty() && self.recipe.format == FORMAT {
                    return Err(RecipeError::Parse {
                        message: format!(
                            "step {}: loft rails need the rational-chart correspondence of format 4 or later",
                            self.step
                        ),
                    });
                }
                if rails.iter().collect::<BTreeSet<_>>().len() != rails.len() {
                    return Err(RecipeError::Parse {
                        message: format!("step {}: a loft names each rail once", self.step),
                    });
                }
                if sections.len() < 2 {
                    return Err(RecipeError::LoftSections {
                        step: self.step.clone(),
                    });
                }
                let Operation::Sketch {
                    loops: first_loops, ..
                } = self.op(&sections[0].profile)
                else {
                    unreachable!("inputs() checked the first section is a sketch");
                };
                for section in sections {
                    let Operation::Sketch { loops, .. } = self.op(&section.profile) else {
                        unreachable!("inputs() checked the section is a sketch");
                    };
                    if self.recipe.format != FORMAT && loops.len() != first_loops.len() {
                        return Err(RecipeError::LoftLoops {
                            step: self.step.clone(),
                            profile: section.profile.clone(),
                            expected: first_loops.len(),
                            found: loops.len(),
                        });
                    }
                    let mut used = BTreeSet::new();
                    for start in &section.start {
                        self.element(&section.profile, start)?;
                        let lp = loops
                            .iter()
                            .position(|l| l.0.iter().any(|s| s.id() == start))
                            .expect("element() found the segment");
                        used.insert(lp);
                    }
                    if used.len() != section.start.len() || used.len() != loops.len() {
                        return Err(RecipeError::LoftStarts {
                            step: self.step.clone(),
                            profile: section.profile.clone(),
                        });
                    }
                }
                Ok(())
            }
            Operation::Chamfer {
                edges: EdgeSelection::All,
                other_distance: Some(_),
                ..
            } => Err(RecipeError::AsymmetricAll {
                step: self.step.clone(),
            }),
            Operation::ImportStep { file, .. }
            | Operation::ImportIges { file, .. }
            | Operation::ImportMesh { file, .. }
            | Operation::ScanImport { file, .. } => {
                let hex = |c: u8| c.is_ascii_digit() || (b'a'..=b'f').contains(&c);
                if file.sha256.len() != 64 || !file.sha256.bytes().all(hex) {
                    return Err(RecipeError::FileHash {
                        step: self.step.clone(),
                    });
                }
                match op {
                    // RECIPE.md section 4.18.2: the policy's own limits are the
                    // importer's to check; its format is the recipe's.
                    Operation::ImportIges {
                        repair: Some(policy),
                        ..
                    } if policy.format != crate::IGES_REPAIR_POLICY_FORMAT => {
                        Err(RecipeError::Parse {
                            message: format!(
                                "step {}: import_iges repair must have format {}",
                                self.step,
                                crate::IGES_REPAIR_POLICY_FORMAT
                            ),
                        })
                    }
                    // RECIPE.md section 4.19.1: a recipe error for this non-solid value.
                    Operation::ScanImport { scale, .. }
                        if scale.value().sign() != catallax_numbers::Sign::Positive =>
                    {
                        Err(RecipeError::Parse {
                            message: format!(
                                "step {}: scan_import scale must be positive",
                                self.step
                            ),
                        })
                    }
                    _ => Ok(()),
                }
            }
            Operation::Imprint {
                tool,
                path,
                direction,
                faces,
                ..
            } => {
                let invalid = |detail: &str| RecipeError::Parse {
                    message: format!("step {}: {detail}", self.step),
                };
                if tool.is_some() == path.is_some() {
                    return Err(invalid(
                        "an imprint takes exactly one of a tool body and a path",
                    ));
                }
                if direction.is_some() && path.is_none() {
                    return Err(invalid(
                        "an imprint's direction projects a path; a tool body takes none",
                    ));
                }
                if !faces.is_empty() && direction.is_none() {
                    return Err(invalid(
                        "an imprint's faces take a projection, which needs a direction",
                    ));
                }
                if direction.as_ref().is_some_and(zero_vector) {
                    return Err(invalid("an imprint's direction must not be zero"));
                }
                Ok(())
            }
            Operation::Split {
                plane,
                path,
                direction,
                ..
            } => {
                let invalid = |detail: &str| RecipeError::Parse {
                    message: format!("step {}: {detail}", self.step),
                };
                if plane.is_some() == path.is_some() {
                    return Err(invalid("a split takes exactly one of a plane and a path"));
                }
                if path.is_some() != direction.is_some() {
                    return Err(invalid(
                        "a split by a path needs a direction, and only a path takes one",
                    ));
                }
                if direction.as_ref().is_some_and(zero_vector) {
                    return Err(invalid("a split's direction must not be zero"));
                }
                Ok(())
            }
            _ => Ok(()),
        }
    }

    /// The operation of an earlier step that `inputs()` or `origin()` already found.
    fn op(&self, id: &StepId) -> &Operation {
        &self.recipe.steps[self.index[id]].op
    }

    /// Checks that the earlier step `of` has the element `element`.
    fn element(&self, of: &StepId, element: &ElementId) -> Result<(), RecipeError> {
        if self.op(of).elements().contains(&element) {
            Ok(())
        } else {
            Err(RecipeError::UnknownElement {
                step: self.step.clone(),
                of: of.clone(),
                element: element.clone(),
            })
        }
    }

    /// Finds the step a name mentions, which must come before step number `before`.
    fn earlier(&self, origin: &StepId, before: usize) -> Result<usize, RecipeError> {
        match self.index.get(origin) {
            Some(&i) if i < before => Ok(i),
            _ => Err(RecipeError::UnknownOrigin {
                step: self.step.clone(),
                origin: origin.clone(),
            }),
        }
    }

    fn pattern(&self, pattern: &OriginPattern) -> Result<(), RecipeError> {
        let i = self.earlier(&pattern.step, usize::MAX)?;
        if !makes_faces(&self.recipe.steps[i].op) {
            return Err(RecipeError::NoFaces {
                step: self.step.clone(),
                origin: pattern.step.clone(),
            });
        }
        match &pattern.role {
            Some(role) => self.role(i, role),
            None => Ok(()),
        }
    }

    /// Checks an origin made by a step before step number `before`.
    fn origin(&self, origin: &Origin, before: usize) -> Result<(), RecipeError> {
        let i = self.earlier(&origin.step, before)?;
        self.role(i, &origin.role)
    }

    fn edge(&self, edge: &EdgeName, before: usize) -> Result<(), RecipeError> {
        edge.between()
            .iter()
            .try_for_each(|o| self.origin(o, before))
    }

    fn vertex(&self, vertex: &VertexName, before: usize) -> Result<(), RecipeError> {
        vertex
            .faces()
            .iter()
            .try_for_each(|o| self.origin(o, before))
    }

    /// Checks that step number `i` makes faces with `role`. Names inside the role must
    /// come from steps before `i`, since they name faces of its input.
    fn role(&self, i: usize, role: &Role) -> Result<(), RecipeError> {
        let step = &self.recipe.steps[i];
        let wrong = |name: String| RecipeError::WrongRole {
            step: self.step.clone(),
            origin: step.id.clone(),
            role: name,
        };
        let no_copy = |instance: u32| RecipeError::NoSuchCopy {
            step: self.step.clone(),
            origin: step.id.clone(),
            instance,
        };
        use Operation as O;
        match (&step.op, role) {
            (O::Block { .. } | O::Cylinder { .. }, Role::Start | Role::End) => Ok(()),
            (O::Cone { base_radius, .. }, Role::Start)
                if base_radius.value().sign() == catallax_numbers::Sign::Positive =>
            {
                Ok(())
            }
            (O::Cone { top_radius, .. }, Role::End)
                if top_radius.value().sign() == catallax_numbers::Sign::Positive =>
            {
                Ok(())
            }
            (
                O::Block { .. },
                Role::Side {
                    segment,
                    path: None,
                },
            ) if matches!(segment.as_str(), "x_min" | "x_max" | "y_min" | "y_max") => Ok(()),
            (
                O::Cylinder { .. } | O::Sphere { .. } | O::Cone { .. } | O::Torus { .. },
                Role::Side {
                    segment,
                    path: None,
                },
            ) if segment.as_str() == "wall" => Ok(()),
            (
                O::Extrude { .. }
                | O::ExtrudeTapered { .. }
                | O::ExtrudeOnFace { .. }
                | O::ExtrudeTo { .. }
                | O::ExtrudeFrom { .. }
                | O::ExtrudeNext { .. }
                | O::Revolve { .. }
                | O::Sweep { .. }
                | O::Loft { .. },
                Role::Start | Role::End,
            ) => Ok(()),
            // A wrap's scribed region and its raised or sunk cap.
            (O::Wrap { mode, .. }, Role::Start) if *mode == crate::operation::WrapMode::Scribe => {
                Ok(())
            }
            (O::Wrap { mode, .. }, Role::End) if *mode != crate::operation::WrapMode::Scribe => {
                Ok(())
            }
            (
                O::ExtrudeThrough {
                    side:
                        Some(
                            crate::operation::ThroughSide::Forward
                            | crate::operation::ThroughSide::Backward,
                        ),
                    ..
                },
                Role::Start,
            ) => Ok(()),
            (
                O::Extrude { profile, .. }
                | O::ExtrudeTapered { profile, .. }
                | O::ExtrudeOnFace { profile, .. }
                | O::ExtrudeThrough { profile, .. }
                | O::ExtrudeTo { profile, .. }
                | O::ExtrudeFrom { profile, .. }
                | O::ExtrudeNext { profile, .. }
                | O::Revolve { profile, .. },
                Role::Side {
                    segment,
                    path: None,
                },
            ) => self.element(profile, segment),
            (
                O::Wrap { profile, mode, .. },
                Role::Side {
                    segment,
                    path: None,
                },
            ) if *mode != crate::operation::WrapMode::Scribe => self.element(profile, segment),
            (
                O::Sweep { profile, path, .. },
                Role::Side {
                    segment,
                    path: Some(along),
                },
            ) => {
                self.element(profile, segment)?;
                self.element(path, along)
            }
            (O::Sweep { path, .. }, Role::Envelope { path: along }) => self.element(path, along),
            (
                O::Loft { sections, .. },
                Role::Side {
                    segment,
                    path: None,
                },
            ) => self.element(&sections[0].profile, segment),
            (
                O::Fill {
                    boundary: Some(path),
                    ..
                },
                Role::Fill {
                    segment: Some(segment),
                },
            ) => self.element(path, segment),
            (O::Fill { body: Some(_), .. }, Role::Fill { segment: None }) => Ok(()),
            (
                O::Hole {
                    at,
                    depth,
                    tip,
                    head,
                    ..
                },
                Role::Hole { at: id, part },
            ) => {
                if !at.iter().any(|p| &p.id == id) {
                    return Err(RecipeError::UnknownElement {
                        step: self.step.clone(),
                        of: step.id.clone(),
                        element: id.clone(),
                    });
                }
                let blind = matches!(depth, HoleDepth::Blind(_));
                let made = match part {
                    HolePart::Start | HolePart::Entry | HolePart::Wall => true,
                    HolePart::Floor => blind && (*tip == HoleTip::Flat || head.is_some()),
                    HolePart::Tip => blind && matches!(tip, HoleTip::Cone(_)),
                    HolePart::CounterboreWall | HolePart::CounterboreFloor => {
                        matches!(head, Some(HoleHead::Counterbore { .. }))
                    }
                    HolePart::Countersink => matches!(head, Some(HoleHead::Countersink { .. })),
                };
                if made {
                    Ok(())
                } else {
                    Err(wrong(format!("hole.{}", part.name())))
                }
            }
            (O::Fillet { .. }, Role::Blend { edge })
            | (O::FilletVariable { .. }, Role::Blend { edge })
            | (O::FilletG2 { .. }, Role::Blend { edge })
            | (O::Chamfer { .. }, Role::Bevel { edge })
            | (O::Shell { .. } | O::ShellGraded { .. } | O::Offset { .. }, Role::Round { edge })
            | (O::Thicken { .. } | O::ThickenGraded { .. }, Role::Rim { edge }) => {
                self.edge(edge, i)
            }
            (O::Thicken { .. } | O::ThickenGraded { .. }, Role::Round { edge })
                if self.recipe.format != FORMAT =>
            {
                self.edge(edge, i)
            }
            (
                O::Fillet { .. } | O::FilletVariable { .. } | O::Chamfer { .. },
                Role::Corner { vertex },
            )
            | (
                O::Shell { .. } | O::ShellGraded { .. } | O::Offset { .. },
                Role::RoundCorner { vertex },
            ) => self.vertex(vertex, i),
            (O::Thicken { .. } | O::ThickenGraded { .. }, Role::RoundCorner { vertex })
                if self.recipe.format != FORMAT =>
            {
                self.vertex(vertex, i)
            }
            (O::Shell { .. } | O::ShellGraded { .. }, Role::Inner { of })
            | (O::Thicken { .. } | O::ThickenGraded { .. }, Role::Offset { of }) => {
                self.origin(of, i)
            }
            // Editing the cage may take a face away. A later reference to it
            // is then lost, which its own step reports.
            (O::Form { .. }, Role::Form { .. }) => Ok(()),
            (O::Pattern { layout, .. }, Role::Copy { instance, of }) => {
                if *instance == 0 || *instance >= layout.count() {
                    return Err(no_copy(*instance));
                }
                self.origin(of, i)
            }
            (O::Mirror { .. }, Role::Copy { instance, of }) => {
                if *instance != 1 {
                    return Err(no_copy(*instance));
                }
                self.origin(of, i)
            }
            (O::Lattice { .. }, Role::Beams)
            | (O::Gyroid { .. }, Role::Surface)
            | (O::SmoothBlend { .. }, Role::Smooth)
            | (
                O::ImportStep { .. } | O::ImportIges { .. } | O::ImportMesh { .. },
                Role::Imported { .. },
            )
            | (O::ImportMesh { .. }, Role::Mesh)
            | (O::Split { .. }, Role::Cut) => Ok(()),
            _ => Err(wrong(role.name().into())),
        }
    }
}
