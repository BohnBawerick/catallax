//! Edits a closed body within its stored tolerances, whatever its surfaces.
//!
//! An imported part that misses its own corners by a rounding error has no
//! exact model, and most have no numerical one. This module reads any opened
//! solid in binary64, together with the tolerance stored on each vertex and
//! edge, and builds the usual features on it: a cut, a boss, a round, a bevel
//! and placed copies.
//!
//! - What an edit does not touch keeps its geometry, and nothing is fitted
//!   twice. A new edge is the line, circle or ellipse two faces share, or a
//!   cubic walked on both and fitted once.
//! - Every edge of a result is measured against its faces, and the largest gap
//!   is stored. A result always states a tolerance and is never exact.
//! - A result is written as STEP with that tolerance in its header and opened
//!   from those bytes ("check once", [`crate::recorded`]). So a result is an
//!   opened body like any other, and reads back as itself.
//!
//! The checks are samples. They establish a closed, oriented boundary whose
//! edges lie on their faces within the stated tolerance; they do not prove
//! that no two faces pass through each other away from their edges.

use std::collections::BTreeMap;

use catallax_numbers::{Decider, Rational, Refusal};
use catallax_recipe::{EdgeSelection, Origin, Role, StepId};
use catallax_topology::{BodyId, Model, numerical as n};

use super::{
    ToleranceOptions, admission,
    opened::{BodyView, OpenedStep},
};

mod blend;
mod boolean;
mod drill;
mod geom;
mod read;
mod roots;
mod section;
mod solid;
mod write;

pub use blend::Blend;
pub use boolean::Kind as BooleanKind;
pub use drill::DrillBand;

use solid::{Solid, refuse};

/// A closed solid of one or more separate lumps, in binary64, with a
/// tolerance on every vertex and edge and the origins of every face.
#[derive(Clone, Debug)]
pub struct EditSolid {
    solid: Solid,
}

/// An edited body, written and opened again.
#[derive(Debug)]
pub struct Published {
    /// The body as any opened file gives it: one entry for each lump.
    pub opened: OpenedStep,
    /// The STEP bytes it was opened from.
    pub bytes: Vec<u8>,
    /// The origins of each face, by its name in the opened body.
    pub origins: BTreeMap<String, Vec<Origin>>,
    /// The tolerance the body states, in millimetres.
    pub tolerance_mm: Rational,
}

fn from_import(error: super::Error) -> Refusal {
    match error {
        super::Error::Numerical(refusal) => refusal,
        super::Error::Source(source) => refuse("tolerant.admission", format!("{source:?}")),
    }
}

impl EditSolid {
    /// Reads every solid of an opened file as one body. A face's origin is
    /// its name in the file.
    pub fn of_opened(
        opened: &OpenedStep,
        step: &StepId,
        only: Option<&str>,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        let origin = |key: &str| {
            vec![Origin {
                step: step.clone(),
                role: Role::Imported { key: key.into() },
            }]
        };
        let mut solid = Solid::default();
        for (index, source) in opened.source().bodies().iter().enumerate() {
            if only.is_some_and(|name| name != source.name()) {
                continue;
            }
            let part = match opened.body(index) {
                Some(BodyView::Tolerant { import, body }) => read::source_body(
                    import.bodies()[body].definition(),
                    import.parsed_source(),
                    import.source().mm_per_unit(),
                    import.angles(),
                    &origin,
                    dec,
                )?,
                Some(BodyView::Numerical(body)) => match numerical(body, &origin, dec) {
                    Ok(part) => part,
                    Err(refusal) if refusal.code == "tolerant.geometry" => {
                        source_part(opened, index, &origin, dec)?
                    }
                    Err(refusal) => return Err(refusal),
                },
                Some(BodyView::Certified { .. }) => source_part(opened, index, &origin, dec)?,
                Some(BodyView::Surfaces { .. }) | None => {
                    return Err(refuse(
                        "tolerant.open",
                        "the imported body is not a closed solid",
                    ));
                }
            };
            solid.append(&part);
        }
        if solid.faces.is_empty() {
            return Err(refuse("tolerant.open", "the file holds no solid"));
        }
        Ok(Self { solid })
    }

    /// Reads a body the numerical checks admitted, with its stored
    /// tolerances.
    pub fn of_numerical(
        body: &n::NumericalBody,
        origins: &dyn Fn(&str) -> Vec<Origin>,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        Ok(Self {
            solid: numerical(body, origins, dec)?,
        })
    }

    /// Reads an exact body of a model, with its faces' origins.
    pub fn of_model(model: &Model, body: BodyId, dec: &mut Decider) -> Result<Self, Refusal> {
        Ok(Self {
            solid: read::model(model, body, &|face| model.face_origins(face).to_vec(), dec)?,
        })
    }

    /// A drill's shape from a point along a direction. `None` where the
    /// bands have no length.
    pub fn drill(
        point: [f64; 3],
        direction: [f64; 3],
        reference: [f64; 3],
        bands: &[DrillBand],
    ) -> Option<Self> {
        drill::solid(point, direction, reference, bands).map(|solid| Self { solid })
    }

    /// The image under a rotation or reflection, given by its rows, and a
    /// shift. `origin` names a copied face from its source's origin.
    pub fn placed(
        &self,
        rows: [[f64; 3]; 3],
        shift: [f64; 3],
        origin: &dyn Fn(&Origin) -> Origin,
    ) -> Self {
        let mut solid = self.solid.placed(&geom::Map { rows, shift });
        for face in &mut solid.faces {
            for own in &mut face.origins {
                *own = origin(own);
            }
        }
        Self { solid }
    }

    /// Joins another body: beside this one where the two are apart, and as
    /// their union where they meet.
    pub fn joined(&self, other: &Self, dec: &mut Decider) -> Result<Self, Refusal> {
        let bounds = [
            solid::Read::new(&self.solid, dec)?.bounds,
            solid::Read::new(&other.solid, dec)?.bounds,
        ];
        let reach = 1e-6 + self.tolerance_mm() + other.tolerance_mm();
        if bounds[0].grown(reach).meets(&bounds[1]) {
            return self.boolean(other, BooleanKind::Unite, dec);
        }
        let mut solid = self.solid.clone();
        solid.append(&other.solid);
        Ok(Self { solid })
    }

    /// The least and greatest corner of the body.
    pub fn bounds(&self, dec: &mut Decider) -> Result<[[f64; 3]; 2], Refusal> {
        let b = solid::Read::new(&self.solid, dec)?.bounds;
        Ok([b.low, b.high])
    }

    /// The Boolean of two solids.
    pub fn boolean(
        &self,
        tool: &Self,
        kind: BooleanKind,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        Ok(Self {
            solid: boolean::boolean(&self.solid, &tool.solid, kind, dec)?,
        })
    }

    /// Rounds or bevels the edges a selection names, and the edges that run on
    /// from them without a corner. `ordered` says that the two setbacks of a
    /// bevel differ, so each edge must match its reference one way only.
    pub fn blend(
        &self,
        selection: &EdgeSelection,
        blend: Blend,
        ordered: bool,
        step: &StepId,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        Ok(Self {
            solid: blend::blend(&self.solid, selection, blend, ordered, step, dec)?,
        })
    }

    /// The largest tolerance stored on the body, in millimetres.
    pub fn tolerance_mm(&self) -> f64 {
        self.solid.tolerance()
    }

    /// The origins of each face.
    pub fn origins(&self) -> impl Iterator<Item = &[Origin]> {
        self.solid.faces.iter().map(|face| face.origins.as_slice())
    }

    /// The first origins of the two faces that meet at the edge nearest a
    /// point.
    pub fn edge_near(&self, p: [f64; 3]) -> Option<[Origin; 2]> {
        let mut users: Vec<Vec<usize>> = vec![Vec::new(); self.solid.edges.len()];
        for (i, face) in self.solid.faces.iter().enumerate() {
            for u in face.loops.iter().flatten() {
                users[u.edge].push(i);
            }
        }
        let mut best: Option<(f64, usize)> = None;
        for (i, e) in self.solid.edges.iter().enumerate() {
            if users[i].len() != 2 || users[i][0] == users[i][1] {
                continue;
            }
            let gap = geom::dist(solid::Chords::of(e, 1e-3).near_point(e, p), p);
            if best.is_none_or(|b| gap < b.0) {
                best = Some((gap, i));
            }
        }
        let [a, b] = users[best?.1][..] else { return None };
        Some([
            self.solid.faces[a].origins.first()?.clone(),
            self.solid.faces[b].origins.first()?.clone(),
        ])
    }

    /// Scratch.
    #[doc(hidden)]
    pub fn debug(&self) {
        let mut dec = Decider::default();
        let read = solid::Read::new(&self.solid, &mut dec).unwrap();
        eprintln!("shells {:?}", self.solid.shells().iter().map(Vec::len).collect::<Vec<_>>());
        if std::env::var("HITS").is_ok() {
            let i = 2;
            let (p, n) = read.inside(i).unwrap();
            eprintln!("{:?}", read.contains(geom::along(p, n, -1e-3), &mut Decider::default()));
            return;
        }
        for i in 0..self.solid.faces.len().min(40) {
            let f = &self.solid.faces[i];
            let kind = format!("{:?}", f.surface);
            let p = read.inside(i);
            let c = p.map(|(p, n)| {
                let q = |s: f64| read.contains(geom::along(p, n, s), &mut Decider::default());
                (q(-1e-3).ok(), q(1e-3).ok())
            });
            eprintln!("face {i} {} same {} loops {:?} points {} inside {:?} contains {:?}", &kind[..kind.len().min(60)], f.same, f.loops.iter().map(Vec::len).collect::<Vec<_>>(), f.points.len(), p, c);
        }
    }

    /// The number of faces.
    pub fn face_count(&self) -> usize {
        self.solid.faces.len()
    }

    /// Writes the body and opens it from the written bytes.
    pub fn publish(&self, dec: &mut Decider) -> Result<Published, Refusal> {
        let written = write::step(&self.solid, dec)?;
        if std::env::var("DEBUG").is_ok() { eprintln!("written {} bytes used {}", written.bytes.len(), catallax_numbers::current_operation_work().used); }
        let sha256 = crate::sha256_hex(&written.bytes);
        let native = admission::import_step(
            &written.bytes,
            &sha256,
            ToleranceOptions::default(),
            dec,
        )
        .map_err(from_import)?;
        if std::env::var("DEBUG").is_ok() { eprintln!("admitted used {}", catallax_numbers::current_operation_work().used); }
        if let Some((_, failure)) = native.body_failures().next() {
            return Err(from_import(failure.error.clone()));
        }
        let tolerance_mm = native
            .bodies()
            .iter()
            .map(|body| body.definition().maximum_tolerance_mm().clone())
            .max()
            .unwrap_or_else(Rational::zero);
        let origins = written
            .faces
            .iter()
            .zip(&self.solid.faces)
            .map(|(id, face)| (format!("#{id}"), face.origins.clone()))
            .collect();
        Ok(Published {
            opened: OpenedStep::of_native(native),
            bytes: written.bytes,
            origins,
            tolerance_mm,
        })
    }
}

fn numerical(
    body: &n::NumericalBody,
    origins: &dyn Fn(&str) -> Vec<Origin>,
    dec: &mut Decider,
) -> Result<Solid, Refusal> {
    read::definition(
        body.definition(),
        &|kind, key| {
            body.stored_tolerance(kind, key)
                .map_or(0.0, |t| t.mm().to_f64_nearest())
        },
        origins,
        dec,
    )
}

/// A body as its file declares it.
fn source_part(
    opened: &OpenedStep,
    index: usize,
    origin: &dyn Fn(&str) -> Vec<Origin>,
    dec: &mut Decider,
) -> Result<Solid, Refusal> {
    let parsed = opened
        .parsed_source()
        .ok_or_else(|| refuse("tolerant.open", "the file's own geometry was not kept"))?;
    let (_, _, contexts) = parsed
        .native_inventory(dec)
        .map_err(|e| from_import(e.into()))?;
    let angles = admission::source_angles(&contexts).map_err(from_import)?;
    let source = opened.source();
    let body = source.bodies()[index]
        .materialize(dec)
        .map_err(from_import)?;
    read::source_body(&body, parsed, source.mm_per_unit(), &angles, origin, dec)
}
