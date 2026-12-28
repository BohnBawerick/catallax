//! Transactional direct edits of admitted imported solids.
//!
//! Entity keys stay scoped to the retained STEP SHA. Geometry construction can
//! be rational, but every resulting material body is separately numerical.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use catallax_numbers::{
    Decider, Rational, Refusal, operation_budget_active, with_operation_budget,
};
use catallax_topology::numerical as n;

use crate::numerical::{ImportError, SewnSurfaceBody};
use crate::planar_arithmetic as a;
use crate::tolerant::ToleranceOptions;
use crate::tolerant::edit::EditSolid;
use crate::tolerant::opened::{BodyView, OpenedStep};
use crate::{Curve, Face, Placement, Surface, Vec3, Vertex};

mod removal;
mod support;

#[cfg(test)]
mod tests;

/// One requested material change, in millimetres and original entity keys.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Edit {
    /// Remove a face and extend its planar neighbours to meet. Three
    /// neighbours meet at one corner; four close the gap along one new edge.
    DeleteFace {
        /// Current source-scoped face key.
        face: String,
    },
    /// Remove a four-sided cylindrical blend between planar side supports, or
    /// the chain of cylindrical blends it meets, such as mitred rounds.
    DeleteFillet {
        /// Current source-scoped cylindrical blend key.
        face: String,
    },
    /// Remove the connected coaxial cavity containing this inward wall.
    DeleteHole {
        /// One inward cylindrical or conical wall of the connected cavity.
        face: String,
    },
    /// Turn a support about a line, then translate it, and reconstruct its
    /// intersections with neighbours. Only a planar support can turn.
    MoveFace {
        /// Current source-scoped face key.
        face: String,
        /// Requested support translation, applied after any turn. It is not a
        /// healing displacement.
        translation_mm: Vec3,
        /// Optional turn about a fixed line, applied before the translation.
        turn: Option<Box<Turn>>,
    },
    /// Positive distance follows the face's material-outward normal.
    OffsetFace {
        /// Current source-scoped face key.
        face: String,
        /// Signed material-outward normal displacement.
        distance_mm: Rational,
    },
    /// Replace the support, retaining and reconstructing its finite boundary.
    ReplaceFace {
        /// Current source-scoped face key.
        face: String,
        /// New geometric support; adjacent trims are reconstructed.
        surface: Box<Surface>,
    },
}

/// A right-handed turn about a fixed line, in millimetres and degrees.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Turn {
    /// A point on the line.
    pub origin_mm: Vec3,
    /// The line's direction, of any non-zero length. Looking against it, the
    /// turn is counter-clockwise.
    pub axis: Vec3,
    /// The turn, in degrees.
    pub angle_degrees: Rational,
}

/// Accuracy of the changed supports and rational endpoint construction only.
/// This never upgrades the resulting body to exact material authority.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Construction {
    /// Rational support changes and exact intersections of retained supports.
    Rational,
    /// Separate numerical support-offset and endpoint-intersection bounds.
    /// Neither is a global source-to-result or topology certificate.
    Numerical {
        /// Absolute whole-plane displacement error, in millimetres. For a
        /// turned plane, the bound holds over the moved face.
        offset_error_upper_mm: Rational,
        /// Distance to a reconstructed boundary intersection, in millimetres.
        intersection_error_upper_mm: Rational,
    },
}

/// Bounded reconstruction of one retained finite line between its vertices.
/// The segment-to-segment displacement bound follows by linear interpolation.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct LineRepair {
    /// Source-scoped shared edge key.
    pub edge: String,
    /// Carrier segment at the current endpoints' projected parameters.
    pub source_segment_mm: [Vec3; 2],
    /// Reconstructed finite segment between the retained endpoint positions.
    pub result_segment_mm: [Vec3; 2],
    /// Outward bound on finite-segment displacement, not whole-body deviation.
    pub error_upper_mm: Rational,
}

/// A retained planar corner reconstructed at its three supporting planes.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct VertexRepair {
    /// Source-scoped shared vertex key.
    pub vertex: String,
    /// Position before this residual correction, after the requested edit.
    pub before_mm: Vec3,
    /// Exact meeting of the three retained rational support planes.
    pub after_mm: Vec3,
    /// Outward point-displacement bound, separate from requested movement.
    pub error_upper_mm: Rational,
}

/// Face correspondence for one completed edit. Failures publish no record.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct EditRecord {
    /// Request that produced this complete derivative.
    pub edit: Edit,
    /// Support construction accuracy, separate from body admission.
    pub construction: Construction,
    /// Retained face keys whose finite definitions changed.
    pub modified_faces: Vec<String>,
    /// Source-scoped face keys removed by this edit.
    pub deleted_faces: Vec<String>,
    /// Explicit source-line corrections needed for closed, healing-free STEP.
    pub line_repairs: Vec<LineRepair>,
    /// Bounded residual corrections at three-plane corners.
    pub vertex_repairs: Vec<VertexRepair>,
}

#[derive(Debug)]
struct Source {
    opened: Arc<OpenedStep>,
    body_index: usize,
    sha256: String,
    body_name: String,
    faces: Arc<[Face]>,
}

/// What an edit made.
#[derive(Clone, Debug)]
enum Material {
    /// Admitted by the numerical checks.
    Sewn(Arc<SewnSurfaceBody>),
    Stated(Arc<Stated>),
}

/// A body that holds within a tolerance it states, as an edit wrote it.
#[derive(Debug)]
pub struct Stated {
    /// The written file, opened. The body is its only one.
    pub opened: Arc<OpenedStep>,
    /// The bytes of that file.
    pub bytes: Vec<u8>,
    /// The key of each face by the name it has in the file.
    pub keys: BTreeMap<String, String>,
}

/// Retained admitted source and complete, separately checked edit derivatives.
/// Clone shares immutable geometry; editing never mutates an earlier result.
#[derive(Clone, Debug)]
pub struct DirectSolid {
    source: Arc<Source>,
    faces: Arc<[Face]>,
    material: Option<Material>,
    history: Vec<EditRecord>,
}

// Source definitions are data, not an admission. Promoted surface shells can
// therefore retain their original face bindings without a Model cast.
fn source_solid(mut file: crate::StepFile, dec: &mut Decider) -> Result<crate::Solid, ImportError> {
    for face in file
        .solids
        .iter_mut()
        .flat_map(|body| &mut body.faces)
        .chain(
            file.surface_models
                .iter_mut()
                .flat_map(|body| &mut body.shells)
                .flat_map(|shell| &mut shell.faces),
        )
    {
        for edge in face
            .loops
            .iter_mut()
            .flat_map(|boundary| &mut boundary.edges)
        {
            if let Curve::Retained(source) = &edge.curve {
                // What an exact build reads, an edit can keep.
                let read = match source.recognized_curve(dec) {
                    Err(crate::ImportRefusal::Unsupported { .. }) => source.built_curve(dec),
                    read => read,
                };
                match read {
                    Ok(curve) => edge.curve = curve,
                    Err(crate::ImportRefusal::ResourceLimit) => {
                        return Err(crate::ImportRefusal::ResourceLimit.into());
                    }
                    Err(_) => {}
                }
            }
        }
        if let Surface::Retained(source) = &face.surface {
            let read = match source.recognized_surface(&face.loops, dec) {
                Err(crate::ImportRefusal::Unsupported { .. }) => {
                    source.built_surface(&face.loops, dec)
                }
                read => read.map(|surface| (surface, false)),
            };
            match read {
                Ok((surface, opposite)) => {
                    face.surface = surface;
                    face.same_sense = face.same_sense != opposite;
                }
                Err(crate::ImportRefusal::ResourceLimit) => {
                    return Err(crate::ImportRefusal::ResourceLimit.into());
                }
                Err(_) => {}
            }
        }
    }
    if file.solids.len() == 1 && file.surface_models.is_empty() {
        return Ok(file.solids.pop().expect("one source solid"));
    }
    if file.solids.is_empty() && file.surface_models.len() == 1 {
        let source = file.surface_models.pop().expect("one source surface body");
        return Ok(crate::Solid::of_shells(
            source.name,
            source.shells.into_iter().map(|shell| shell.faces),
        ));
    }
    Err(bad(
        "direct.body-kind",
        "direct edits require one source body",
    ))
}

impl DirectSolid {
    /// Start from the actual admitted imported solid, not a closed declaration.
    /// Keep its existing material and proof without rebuilding it from retained
    /// pre-repair declarations. Only a requested edit constructs new material.
    pub fn from_opened(
        opened: Arc<OpenedStep>,
        index: usize,
        dec: &mut Decider,
    ) -> Result<Self, ImportError> {
        if !operation_budget_active() {
            return with_operation_budget(n::DEFAULT_WORK, || {
                Self::from_opened(opened, index, dec)
            })
            .0;
        }
        match opened.body(index) {
            Some(BodyView::Certified { model, body })
                if model.body(body).kind == catallax_topology::BodyKind::Solid => {}
            Some(BodyView::Numerical(body))
                if body.kind() == catallax_topology::BodyKind::Solid => {}
            Some(BodyView::Tolerant { .. }) => {}
            _ => {
                return Err(bad(
                    "direct.not-solid",
                    "direct edits require an admitted imported solid",
                ));
            }
        }
        let solid = source_solid(opened.source().body_definition(index, dec)?, dec)?;
        let faces: Arc<[Face]> = solid.faces.into();
        let current_faces = if let Some(repaired) = opened.repaired_faces(index) {
            Arc::clone(repaired)
        } else if let Some((import, body)) = opened.tolerant_admission().and_then(|import| {
            import
                .bodies()
                .binary_search_by_key(&index, |body| body.source_index())
                .ok()
                .map(|body| (import, body))
        }) {
            Arc::<[Face]>::from(source_solid(import.body_definition(body, dec)?, dec)?.faces)
        } else if let Some(healed) = opened.bodies()[index].healing() {
            let mut definition = healed.definition(dec)?;
            if definition.solids.len() != 1 || !definition.surface_models.is_empty() {
                return Err(bad(
                    "direct.body-kind",
                    "retained source healing must describe one solid",
                ));
            }
            Arc::<[Face]>::from(
                definition
                    .solids
                    .pop()
                    .expect("checked one healed solid")
                    .faces,
            )
        } else {
            faces.clone()
        };
        let source = Arc::new(Source {
            sha256: opened.source().source_sha256().to_owned(),
            body_name: solid.name,
            faces: faces.clone(),
            opened,
            body_index: index,
        });
        Ok(Self {
            source,
            faces: current_faces,
            material: None,
            history: Vec::new(),
        })
    }

    /// SHA-256 of the original imported bytes, never a derivative fingerprint.
    pub fn source_sha256(&self) -> &str {
        &self.source.sha256
    }
    /// Original source-scoped solid key.
    pub fn source_body_name(&self) -> &str {
        &self.source.body_name
    }
    /// Original retained definitions, in millimetres, without edit mutation.
    pub fn source_faces(&self) -> &[Face] {
        &self.source.faces
    }
    /// Complete current derivative definitions.
    /// A certified body from a source repair retry uses the faces that passed
    /// the build, including any bounded incidence projection.
    pub fn faces(&self) -> &[Face] {
        &self.faces
    }
    /// Original admitted material before editing. Afterwards numerical material,
    /// or a body of an opened file within a tolerance it states, whichever kind
    /// of view that file gives ([`Self::stated`]).
    /// A repaired certified input retains its original repair marks and evidence.
    pub fn body(&self) -> BodyView<'_> {
        match &self.material {
            Some(Material::Sewn(material)) => BodyView::Numerical(material.body()),
            Some(Material::Stated(stated)) => stated
                .opened
                .body(0)
                .expect("an edited body is the one of its file"),
            None => self
                .source
                .opened
                .body(self.source.body_index)
                .expect("retained admitted source"),
        }
    }
    /// Sewing, source-pair and finite reconstruction evidence for a derivative.
    /// The initial editor retains the original OpenedStep admission instead.
    pub fn admission(&self) -> Option<&SewnSurfaceBody> {
        match &self.material {
            Some(Material::Sewn(material)) => Some(material),
            _ => None,
        }
    }
    /// The file an edit wrote and opened, where its result holds within a
    /// tolerance it states. Draw, measure and save such a body as that file's.
    pub fn stated(&self) -> Option<&Arc<Stated>> {
        match &self.material {
            Some(Material::Stated(stated)) => Some(stated),
            _ => None,
        }
    }
    /// Completed edits in order; refused requests never enter this history.
    pub fn history(&self) -> &[EditRecord] {
        &self.history
    }

    /// Construct privately, sew, rebuild finite charts, and admit the complete
    /// result before publishing it. A refusal leaves both source and input intact.
    pub fn apply(
        &self,
        edit: Edit,
        sewing: ToleranceOptions,
        options: n::NumericalOptions,
        dec: &mut Decider,
    ) -> Result<Self, ImportError> {
        if !operation_budget_active() {
            return with_operation_budget(n::DEFAULT_WORK, || {
                self.apply(edit, sewing, options, dec)
            })
            .0;
        }
        if let Some((face, by)) = self.flat_move(&edit)? {
            // Where the face, its neighbours and their corners have an exact
            // construction, the numerical checks admit the body as a whole.
            let fitted = !matches!(self.material, Some(Material::Stated(_)));
            if fitted {
                let made = catallax_numbers::refund_on_refusal(|| {
                    self.apply_fitted(edit.clone(), sewing.clone(), options.clone(), dec)
                });
                match made {
                    Err(ImportError::Numerical(refusal)) if refusal.code == "direct.no-change" => {
                        return Err(refusal.into());
                    }
                    Err(_) => {}
                    made => return made,
                }
            }
            return self.apply_flat(edit, &face, by, dec);
        }
        self.apply_fitted(edit, sewing, options, dec)
    }

    /// The key of the flat face an edit moves without turning it, and how far
    /// along its outward normal.
    fn flat_move(&self, edit: &Edit) -> Result<Option<(String, f64)>, ImportError> {
        let (Edit::MoveFace {
            face, turn: None, ..
        }
        | Edit::OffsetFace { face, .. }) = edit
        else {
            return Ok(None);
        };
        let own = &self.faces[index(&self.faces, face)?];
        let Surface::Plane(plane) = &own.surface else {
            return Ok(None);
        };
        let by = match edit {
            Edit::OffsetFace { distance_mm, .. } => distance_mm.to_f64_nearest(),
            Edit::MoveFace { translation_mm, .. } => {
                let [axis, by] = [&plane.axis, translation_mm]
                    .map(|v| v.each_ref().map(Rational::to_f64_nearest));
                let long = axis.iter().map(|x| x * x).sum::<f64>().sqrt();
                let along = axis.iter().zip(by).map(|(a, b)| a * b).sum::<f64>() / long;
                if own.same_sense { along } else { -along }
            }
            _ => return Ok(None),
        };
        Ok(Some((face.clone(), by)))
    }

    /// Moves a flat face of the body as it stands, within its tolerances.
    fn apply_flat(
        &self,
        edit: Edit,
        face: &str,
        by: f64,
        dec: &mut Decider,
    ) -> Result<Self, ImportError> {
        let (opened, body, keys) = match &self.material {
            None => (
                Arc::clone(&self.source.opened),
                self.source.body_index,
                None,
            ),
            Some(Material::Stated(stated)) => (Arc::clone(&stated.opened), 0, Some(&stated.keys)),
            Some(Material::Sewn(_)) => (Arc::clone(&self.source.opened), 0, None),
        };
        let step = catallax_recipe::StepId::new("part").expect("a step name");
        // A face's key by its name in the file that is moved.
        let key = |name: &str| -> String {
            let own = keys.and_then(|keys| keys.get(name));
            own.map_or(name, String::as_str).to_owned()
        };
        let solid = match &self.material {
            Some(Material::Sewn(sewn)) => {
                let origins = |key: &str| {
                    vec![catallax_recipe::Origin {
                        step: step.clone(),
                        role: catallax_recipe::Role::Imported { key: key.into() },
                    }]
                };
                EditSolid::of_numerical(sewn.body(), &origins, dec)?
            }
            _ => {
                let name = opened.source().bodies()[body].name().to_owned();
                EditSolid::of_opened(&opened, &step, Some(&name), dec)?
            }
        };
        let named = |origin: &catallax_recipe::Origin| match &origin.role {
            catallax_recipe::Role::Imported { key: name } => Some(key(name)),
            _ => None,
        };
        let own = |origin: &catallax_recipe::Origin| named(origin).as_deref() == Some(face);
        let (solid, changed) = solid.move_flat_face(&own, by, &step, dec)?;
        let made = solid.publish(dec)?;
        if made.opened.bodies().len() != 1 {
            return Err(bad(
                "direct.move-face",
                "the face cannot move that far: the body would come apart",
            ));
        }
        let keys = self.keys_after(face, &made.origins, &named);
        let now = Self::from_opened(Arc::clone(&made.opened), 0, dec)?;
        let mut faces = now.faces.to_vec();
        for face in &mut faces {
            if let Some(key) = keys.get(&face.name) {
                face.name.clone_from(key);
            }
        }
        let left: BTreeSet<&str> = faces.iter().map(|face| face.name.as_str()).collect();
        let deleted_faces = self
            .faces
            .iter()
            .filter(|face| !left.contains(face.name.as_str()))
            .map(|face| face.name.clone())
            .collect();
        let mut modified_faces: Vec<String> = changed
            .iter()
            .filter_map(|origins| origins.iter().find_map(&named))
            .collect();
        modified_faces.sort();
        modified_faces.dedup();
        let mut history = self.history.clone();
        history.push(EditRecord {
            edit,
            construction: Construction::Numerical {
                offset_error_upper_mm: Rational::zero(),
                intersection_error_upper_mm: made.tolerance_mm.clone(),
            },
            modified_faces,
            deleted_faces,
            line_repairs: Vec::new(),
            vertex_repairs: Vec::new(),
        });
        dec.check_deadline()?;
        Ok(Self {
            source: self.source.clone(),
            faces: faces.into(),
            material: Some(Material::Stated(Arc::new(Stated {
                opened: made.opened,
                bytes: made.bytes,
                keys,
            }))),
            history,
        })
    }

    /// A key for each face of a body that a move made, by the face's name in the
    /// file. A face keeps its key, and one that was parted keeps it on its first
    /// part. The other parts and the new walls beside the moved face are new
    /// faces: each takes a key that no face of this body has or ever had, so that
    /// a key a person holds never comes to mean another face.
    fn keys_after(
        &self,
        moved: &str,
        origins: &BTreeMap<String, Vec<catallax_recipe::Origin>>,
        named: &dyn Fn(&catallax_recipe::Origin) -> Option<String>,
    ) -> BTreeMap<String, String> {
        let mut taken: BTreeSet<String> = self.faces.iter().map(|face| face.name.clone()).collect();
        for record in &self.history {
            taken.extend(record.modified_faces.iter().cloned());
            taken.extend(record.deleted_faces.iter().cloned());
        }
        let mut kept: BTreeSet<String> = BTreeSet::new();
        // In the order they are written in: "#90" before "#128".
        let mut names: Vec<&String> = origins.keys().collect();
        names.sort_by_key(|name| (name.len(), *name));
        let mut keys = BTreeMap::new();
        for name in names {
            let own = origins[name].iter().find_map(named);
            let key = match &own {
                Some(key) if kept.insert(key.clone()) => key.clone(),
                _ => {
                    let from = own.as_deref().unwrap_or(moved);
                    let mut count = 2;
                    loop {
                        let key = format!("{from}/{count}");
                        if taken.insert(key.clone()) {
                            break key;
                        }
                        count += 1;
                    }
                }
            };
            keys.insert(name.clone(), key);
        }
        keys
    }

    /// Reconstructs the faces an edit changes and admits the whole numerically.
    fn apply_fitted(
        &self,
        edit: Edit,
        sewing: ToleranceOptions,
        options: n::NumericalOptions,
        dec: &mut Decider,
    ) -> Result<Self, ImportError> {
        charge_copy(&self.faces, dec)?;
        let mut faces = self.faces.to_vec();
        let construction = match &edit {
            Edit::DeleteFace { face } => {
                removal::face(&mut faces, face, false, &options.tolerance_mm, dec)?
            }
            Edit::DeleteFillet { face } => {
                // A chain of blends runs only where the four-sided rule refuses.
                let mut single = faces.clone();
                match removal::face(&mut single, face, true, &options.tolerance_mm, dec) {
                    Ok(construction) => {
                        faces = single;
                        construction
                    }
                    Err(ImportError::Numerical(refusal)) if refusal.code.starts_with("direct.") => {
                        match removal::chain(&mut faces, face, &options.tolerance_mm, dec)? {
                            Some(construction) => construction,
                            None => return Err(refusal.into()),
                        }
                    }
                    Err(error) => return Err(error),
                }
            }
            Edit::DeleteHole { face } => {
                // Conical walls join only where the cylinders alone refuse.
                let mut cylinders = faces.clone();
                match removal::hole(&mut cylinders, face, false, dec) {
                    Ok(construction) => {
                        faces = cylinders;
                        construction
                    }
                    Err(ImportError::Numerical(refusal)) if refusal.code.starts_with("direct.") => {
                        removal::hole(&mut faces, face, true, dec)?
                    }
                    Err(error) => return Err(error),
                }
            }
            Edit::MoveFace {
                face,
                translation_mm,
                turn,
            } => {
                // Tangent blends follow only where the face alone refuses.
                let mut alone = faces.clone();
                match support::move_face(
                    &mut alone,
                    face,
                    translation_mm,
                    turn.as_deref(),
                    &options.tolerance_mm,
                    dec,
                ) {
                    Ok(construction) => {
                        faces = alone;
                        construction
                    }
                    Err(ImportError::Numerical(refusal))
                        if turn.is_none() && refusal.code.starts_with("direct.") =>
                    {
                        match support::carry(
                            &mut faces,
                            face,
                            translation_mm,
                            Rational::zero(),
                            &options.tolerance_mm,
                            dec,
                        )? {
                            Some(construction) => construction,
                            None => return Err(refusal.into()),
                        }
                    }
                    Err(error) => return Err(error),
                }
            }
            Edit::OffsetFace { face, distance_mm } => {
                let mut alone = faces.clone();
                match support::offset(&mut alone, face, distance_mm, &options, dec) {
                    Ok(construction) => {
                        faces = alone;
                        construction
                    }
                    Err(ImportError::Numerical(refusal)) if refusal.code.starts_with("direct.") => {
                        match support::carry_offset(
                            &mut faces,
                            face,
                            distance_mm,
                            &options.tolerance_mm,
                            dec,
                        )? {
                            Some(construction) => construction,
                            None => return Err(refusal.into()),
                        }
                    }
                    Err(error) => return Err(error),
                }
            }
            Edit::ReplaceFace { face, surface } => {
                support::replace(&mut faces, face, surface, dec)?
            }
        };
        self.admit_edit(edit, faces, construction, sewing, options, dec)
    }

    fn admit_edit(
        &self,
        edit: Edit,
        mut faces: Vec<Face>,
        construction: Construction,
        sewing: ToleranceOptions,
        options: n::NumericalOptions,
        dec: &mut Decider,
    ) -> Result<Self, ImportError> {
        if let Construction::Numerical {
            offset_error_upper_mm,
            intersection_error_upper_mm,
        } = &construction
            && (offset_error_upper_mm > &options.tolerance_mm
                || intersection_error_upper_mm > &options.tolerance_mm)
        {
            return Err(bad(
                "direct.intersection-bound",
                "construction error exceeds the stated numerical tolerance",
            ));
        }
        let line_cap = a::minimum(options.tolerance_mm.clone(), sewing.maximum_mm.clone(), dec)?;
        let mut vertex_repairs = reconstruct_planar_vertices(&mut faces, &line_cap, dec)?;
        let mut line_repairs = reconstruct_lines(&mut faces, &line_cap, dec)?;
        let changed = {
            let by_name: BTreeMap<_, _> = faces.iter().map(|f| (f.name.as_str(), f)).collect();
            let mut changed = false;
            for previous in self.faces.iter() {
                dec.charge_work(1)?;
                match by_name.get(previous.name.as_str()) {
                    None => changed = true,
                    Some(next) if previous != *next => {
                        if let (Some(old), Some(new)) =
                            (polygon_winding(previous, dec)?, polygon_winding(next, dec)?)
                            && (old != new || new == catallax_numbers::Sign::Zero)
                        {
                            return Err(bad(
                                "direct.topology-change",
                                "the edit reverses or collapses an adjacent planar boundary",
                            ));
                        }
                        changed = true;
                    }
                    _ => {}
                }
            }
            changed
        };
        if !changed {
            return Err(bad(
                "direct.no-change",
                "the request does not change the retained geometry",
            ));
        }
        let material = crate::numerical::sew_with_reconstruction(
            &self.source.body_name,
            &faces,
            sewing,
            options,
            |sewn, dec| {
                vertex_repairs.extend(reconstruct_planar_vertices(sewn, &line_cap, dec)?);
                line_repairs.extend(reconstruct_lines(sewn, &line_cap, dec)?);
                Ok(())
            },
            dec,
        )?;
        drop(faces);
        let faces = material.shared_faces();
        let by_name: BTreeMap<_, _> = faces.iter().map(|f| (f.name.as_str(), f)).collect();
        let mut modified_faces = Vec::new();
        let mut deleted_faces = Vec::new();
        for previous in self.faces.iter() {
            dec.charge_work(1)?;
            match by_name.get(previous.name.as_str()) {
                None => deleted_faces.push(previous.name.clone()),
                Some(next) if previous != *next => modified_faces.push(previous.name.clone()),
                _ => {}
            }
        }
        let mut history = self.history.clone();
        history.push(EditRecord {
            edit,
            construction,
            modified_faces,
            deleted_faces,
            line_repairs,
            vertex_repairs,
        });
        dec.check_deadline()?;
        Ok(Self {
            source: self.source.clone(),
            faces,
            material: Some(Material::Sewn(Arc::new(material))),
            history,
        })
    }
}

fn bad(code: &'static str, detail: &str) -> ImportError {
    Refusal::new(code, detail).into()
}

fn index(faces: &[Face], key: &str) -> Result<usize, ImportError> {
    faces.iter().position(|f| f.name == key).ok_or_else(|| {
        bad(
            "direct.face-key",
            "the selected face is absent from the current solid",
        )
    })
}

fn plane(surface: &Surface) -> Result<&Placement, ImportError> {
    match surface {
        Surface::Plane(p) => Ok(p),
        _ => Err(bad(
            "direct.neighbourhood",
            "this intersection requires planar adjacent supports",
        )),
    }
}

fn parallel(a0: &Vec3, b: &Vec3, dec: &mut Decider) -> Result<bool, ImportError> {
    Ok(crate::exact::is_zero(&a::cross(a0, b, dec)?))
}

fn triple(p: [&Placement; 3], dec: &mut Decider) -> Result<Vec3, ImportError> {
    meet(p, dec)?.ok_or_else(|| {
        bad(
            "direct.intersection",
            "three supports do not have a unique finite intersection",
        )
    })
}

/// The one point where three planes meet, or none when their normals are dependent.
fn meet(p: [&Placement; 3], dec: &mut Decider) -> Result<Option<Vec3>, ImportError> {
    let cross = [
        a::cross(&p[1].axis, &p[2].axis, dec)?,
        a::cross(&p[2].axis, &p[0].axis, dec)?,
        a::cross(&p[0].axis, &p[1].axis, dec)?,
    ];
    let det = a::dot(&p[0].axis, &cross[0], dec)?;
    if det.is_zero() {
        return Ok(None);
    }
    let mut result = [Rational::zero(), Rational::zero(), Rational::zero()];
    for i in 0..3 {
        let scale = a::arithmetic(&a::dot(&p[i].axis, &p[i].origin, dec)?, &det, '/', dec)?;
        result = a::offset(&result, &cross[i], &scale, '+', dec)?;
    }
    Ok(Some(result))
}

fn owners(
    faces: &[Face],
    dec: &mut Decider,
) -> Result<BTreeMap<String, BTreeSet<usize>>, ImportError> {
    let mut result: BTreeMap<String, BTreeSet<usize>> = BTreeMap::new();
    for (i, face) in faces.iter().enumerate() {
        for bound in &face.loops {
            for edge in &bound.edges {
                dec.charge_work(1)?;
                result.entry(edge.edge.clone()).or_default().insert(i);
            }
        }
    }
    Ok(result)
}

fn vertex_owners(
    faces: &[Face],
    dec: &mut Decider,
) -> Result<BTreeMap<String, BTreeSet<usize>>, ImportError> {
    let mut result: BTreeMap<String, BTreeSet<usize>> = BTreeMap::new();
    for (i, face) in faces.iter().enumerate() {
        for bound in &face.loops {
            for edge in &bound.edges {
                dec.charge_work(1)?;
                result.entry(edge.start.name.clone()).or_default().insert(i);
                result.entry(edge.end.name.clone()).or_default().insert(i);
            }
        }
    }
    Ok(result)
}

fn charge_copy(faces: &[Face], dec: &mut Decider) -> Result<(), ImportError> {
    // Reserve topology copying before allocation; sewing separately meters the
    // complete carrier data and performs its own input/resource checks.
    for face in faces {
        dec.charge_work(1 + face.name.len() as u64)?;
        for boundary in &face.loops {
            dec.charge_work(1 + boundary.edges.len() as u64 * 64)?;
        }
    }
    Ok(())
}

/// Update every use of shared vertices and reconstruct incident straight edges.
fn update_vertices(
    faces: &mut [Face],
    vertices: &BTreeMap<String, Vertex>,
    circles: &BTreeMap<String, Curve>,
    dec: &mut Decider,
) -> Result<(), ImportError> {
    for face in faces {
        for boundary in &mut face.loops {
            if let Some(v) = &mut boundary.vertex
                && let Some(next) = vertices.get(&v.name)
            {
                *v = next.clone();
            }
            for edge in &mut boundary.edges {
                dec.charge_work(1)?;
                let changed = vertices.contains_key(&edge.start.name)
                    || vertices.contains_key(&edge.end.name);
                if let Some(v) = vertices.get(&edge.start.name) {
                    edge.start = v.clone();
                }
                if let Some(v) = vertices.get(&edge.end.name) {
                    edge.end = v.clone();
                }
                if let Some(curve) = circles.get(&edge.edge) {
                    edge.curve = curve.clone();
                } else if changed {
                    if !matches!(edge.curve, Curve::Line(..)) {
                        return Err(bad(
                            "direct.boundary-curve",
                            "a moved curved boundary needs a supported reconstructed carrier",
                        ));
                    }
                    let mut direction = a::sub(&edge.end.point, &edge.start.point, dec)?;
                    if crate::exact::is_zero(&direction) {
                        return Err(bad(
                            "direct.topology-change",
                            "the edit collapses an incident edge",
                        ));
                    }
                    if !edge.curve_same_sense {
                        for component in &mut direction {
                            *component = -&*component;
                        }
                    }
                    edge.curve = Curve::Line(edge.start.point.clone(), direction);
                }
            }
        }
    }
    Ok(())
}

fn polygon_winding(
    face: &Face,
    dec: &mut Decider,
) -> Result<Option<catallax_numbers::Sign>, ImportError> {
    let Surface::Plane(plane) = &face.surface else {
        return Ok(None);
    };
    let Some(boundary) = face.outer_bound().map(|outer| &face.loops[outer]) else {
        return Ok(None);
    };
    if boundary
        .edges
        .iter()
        .any(|e| !matches!(e.curve, Curve::Line(..)))
    {
        return Ok(None);
    }
    let mut area = [Rational::zero(), Rational::zero(), Rational::zero()];
    for edge in &boundary.edges {
        let (start, end) = if edge.forward {
            (&edge.start.point, &edge.end.point)
        } else {
            (&edge.end.point, &edge.start.point)
        };
        let cross = a::cross(start, end, dec)?;
        area = a::offset(&area, &cross, &Rational::one(), '+', dec)?;
    }
    let value = a::dot(&area, &plane.axis, dec)?;
    Ok(Some(if face.same_sense {
        value.sign()
    } else {
        (-value).sign()
    }))
}

fn reconstruct_lines(
    faces: &mut [Face],
    cap: &Rational,
    dec: &mut Decider,
) -> Result<Vec<LineRepair>, ImportError> {
    let mut seen = BTreeSet::new();
    let mut curves = BTreeMap::new();
    let mut repairs = Vec::new();
    for face in faces.iter() {
        for boundary in &face.loops {
            for edge in &boundary.edges {
                dec.charge_work(1)?;
                if !seen.insert(edge.edge.clone()) {
                    continue;
                }
                let Curve::Line(origin, direction) = &edge.curve else {
                    continue;
                };
                let square = a::dot(direction, direction, dec)?;
                if square.is_zero() {
                    return Err(bad(
                        "direct.line-repair",
                        "a retained source line has no direction",
                    ));
                }
                let mut projected = [edge.start.point.clone(), edge.end.point.clone()];
                let mut error = Rational::zero();
                for (point, vertex) in projected
                    .iter_mut()
                    .zip([&edge.start.point, &edge.end.point])
                {
                    let delta = a::sub(vertex, origin, dec)?;
                    let t = a::arithmetic(&a::dot(&delta, direction, dec)?, &square, '/', dec)?;
                    *point = a::offset(origin, direction, &t, '+', dec)?;
                    let squared = a::squared(vertex, point, dec)?;
                    if !squared.is_zero() {
                        let (_, upper) = a::sqrt_enclosure(&squared, dec)?;
                        error = a::maximum(error, upper, dec)?;
                    }
                }
                if error.is_zero() {
                    continue;
                }
                if a::compare(&error, cap, dec)?.is_gt() {
                    return Err(bad(
                        "direct.line-repair",
                        "finite source-line reconstruction exceeds the stated displacement cap",
                    ));
                }
                let mut direction = a::sub(&edge.end.point, &edge.start.point, dec)?;
                if crate::exact::is_zero(&direction) {
                    return Err(bad(
                        "direct.topology-change",
                        "finite line reconstruction would collapse an edge",
                    ));
                }
                if !edge.curve_same_sense {
                    for value in &mut direction {
                        *value = -&*value;
                    }
                }
                curves.insert(
                    edge.edge.clone(),
                    Curve::Line(edge.start.point.clone(), direction),
                );
                repairs.push(LineRepair {
                    edge: edge.edge.clone(),
                    source_segment_mm: projected,
                    result_segment_mm: [edge.start.point.clone(), edge.end.point.clone()],
                    error_upper_mm: error,
                });
            }
        }
    }
    for face in faces {
        for boundary in &mut face.loops {
            for edge in &mut boundary.edges {
                if let Some(curve) = curves.get(&edge.edge) {
                    edge.curve = curve.clone();
                }
            }
        }
    }
    Ok(repairs)
}

fn reconstruct_planar_vertices(
    faces: &mut [Face],
    cap: &Rational,
    dec: &mut Decider,
) -> Result<Vec<VertexRepair>, ImportError> {
    let incidence = vertex_owners(faces, dec)?;
    let vertices: BTreeMap<_, _> = faces
        .iter()
        .flat_map(|f| &f.loops)
        .flat_map(|b| &b.edges)
        .flat_map(|e| [&e.start, &e.end])
        .map(|v| (v.name.as_str(), v))
        .collect();
    let mut moved = BTreeMap::new();
    let mut repairs = Vec::new();
    'vertices: for (key, vertex) in vertices {
        let owners = &incidence[key];
        let mut supports = [None; 3];
        let mut off_plane = false;
        for (j, i) in owners.iter().enumerate() {
            let Surface::Plane(support) = &faces[*i].surface else {
                continue 'vertices;
            };
            if j < 3 {
                supports[j] = Some(support);
            }
            let delta = a::sub(&vertex.point, &support.origin, dec)?;
            off_plane |= !a::dot(&delta, &support.axis, dec)?.is_zero();
        }
        if !off_plane {
            continue;
        }
        if owners.len() != 3 {
            return Err(bad(
                "direct.planar-corner",
                "a displaced planar corner needs three independent support planes",
            ));
        }
        let point = triple(supports.map(|p| p.expect("three planes")), dec)?;
        let square = a::squared(&vertex.point, &point, dec)?;
        let (_, error) = a::sqrt_enclosure(&square, dec)?;
        if a::compare(&error, cap, dec)?.is_gt() {
            return Err(bad(
                "direct.planar-corner",
                "retained planar corner reconstruction exceeds the stated displacement cap",
            ));
        }
        repairs.push(VertexRepair {
            vertex: key.to_owned(),
            before_mm: vertex.point.clone(),
            after_mm: point.clone(),
            error_upper_mm: error,
        });
        moved.insert(key.to_owned(), point);
    }
    // Keep old carriers until reconstruct_lines records their finite residuals.
    for face in faces {
        for boundary in &mut face.loops {
            if let Some(vertex) = &mut boundary.vertex
                && let Some(point) = moved.get(&vertex.name)
            {
                vertex.point = point.clone();
            }
            for edge in &mut boundary.edges {
                for vertex in [&mut edge.start, &mut edge.end] {
                    if let Some(point) = moved.get(&vertex.name) {
                        vertex.point = point.clone();
                    }
                }
            }
        }
    }
    Ok(repairs)
}
