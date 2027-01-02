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

use std::collections::{BTreeMap, BTreeSet};
use weigh::Weighs as _;

use catallax_numbers::{Decider, Rational, Refusal, current_operation_work};
use catallax_recipe::{EdgeSelection, FaceRef, Origin, OriginPattern, Role, StepId};
use catallax_shapes::binary64::SurfaceForm;
use catallax_topology::{BodyId, BodyKind, EdgeId, FaceId, FaceStyle, Model, numerical as n};

use super::opened::OpenedStep;

mod gate;
mod halve;
mod iges;
mod model;
mod steps;
mod taken;
mod weigh;
mod write;

pub(crate) use catallax_edit::cut::boolean;
pub(crate) use catallax_edit::face::{mark, push, split, unroll};
pub(crate) use catallax_edit::hole::{drill, start, upto};
pub(crate) use catallax_edit::hollow::{level, thicken};
pub(crate) use catallax_edit::meet::{bound, section};
#[cfg(test)]
pub(crate) use catallax_edit::round::strip;
pub(crate) use catallax_edit::round::{blend, wedge};
pub(crate) use catallax_edit::{
    check, close, draft, fitted, geom, lumps, outline, seam, sides, solid, swept,
};

use blend::Extra;
pub use blend::{Blend, Corner, RadiusAsk};
pub use boolean::Kind as BooleanKind;
pub use draft::Draft;
pub use drill::DrillBand;
pub use halve::{Halved, halve};
pub use level::{TOO_THICK, too_thick};
pub use start::HoleStart;
pub use steps::EditSheet;
pub use unroll::{Outline, Piece, Sketch};

use super::gaps::{EdgeGap, Gap};
use solid::{Solid, refuse};

/// A closed solid of one or more separate lumps, in binary64, with a
/// tolerance on every vertex and edge and the origins of every face.
#[derive(Clone, Debug)]
pub struct EditSolid {
    solid: Solid,
    /// The file the body was judged in, opened: what `publish` gives out. Whatever
    /// changes what the body is written as, its name too, takes the file away.
    kept: Option<std::sync::Arc<gate::Kept>>,
    /// Where the body is nothing but bodies that were judged or opened as
    /// they stood, each moved and set beside the others: those bodies, each
    /// with its motion. Such a body's file is judged by the motion and the
    /// numbers ([`gate::moved`]).
    copies: Option<Vec<(std::sync::Arc<Solid>, geom::Map)>>,
}

/// A body as a recipe holds it between two steps: a body of the one solid. An edit reads
/// its own copy from it and gives a new one back, so nothing outlives a step that the one
/// solid does not hold.
#[derive(Clone, Debug)]
pub struct StoredSolid {
    model: Model,
    body: BodyId,
    /// The file the body was judged in, as [`EditSolid`] has it.
    kept: Option<std::sync::Arc<gate::Kept>>,
}

impl StoredSolid {
    /// The body as an edit works with it.
    pub fn load(&self, dec: &mut Decider) -> Result<EditSolid, Refusal> {
        Ok(EditSolid {
            solid: taken::loaded(&self.model, self.body, dec)?,
            kept: self.kept.clone(),
            copies: None,
        })
    }
}

/// The motion that moves nothing.
const STILL: geom::Map = geom::Map {
    rows: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
    shift: [0.0; 3],
};

/// An edited body, written and opened again.
#[derive(Debug)]
pub struct Published {
    /// The body as any opened file gives it: one entry for each lump.
    pub opened: std::sync::Arc<OpenedStep>,
    /// The STEP bytes it was opened from.
    pub bytes: Vec<u8>,
    /// The origins of each face, by its name in the opened body.
    pub origins: BTreeMap<String, Vec<Origin>>,
    /// The tolerance the body states, in millimetres.
    pub tolerance_mm: Rational,
    /// How much of it is for the numbers of the file, in millimetres.
    pub rounding_mm: Rational,
    /// Where it touches itself ([`EditSolid::touches`]).
    pub touches: Vec<[f64; 3]>,
}

pub(super) fn from_import(error: super::Error) -> Refusal {
    error.into()
}

/// A point of a face and its surface's normal there, where the whole surface is one
/// plane: a plane, or a spline whose controls lie in one.
fn flat(surface: &geom::Surface) -> Option<PointAndWay> {
    let (point, controls) = match surface {
        geom::Surface::Plane(f) => (f.o, None),
        geom::Surface::Patch(patch) => (patch.controls[0][0], Some(&patch.controls)),
        _ => return None,
    };
    let out = surface.foot(point, None).normal;
    let off = |c: &[f64; 3]| {
        (0..3)
            .map(|i| (c[i] - point[i]) * out[i])
            .sum::<f64>()
            .abs()
    };
    let level = controls.is_none_or(|rows| rows.iter().flatten().all(|c| off(c) < 1e-7));
    level.then_some((point, out))
}

/// A point and a direction there.
pub type PointAndWay = ([f64; 3], [f64; 3]);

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
            if only.is_none_or(|name| name == source.name()) {
                let own = opened_body(opened, index, &origin, dec)?;
                // A result is written with marks that agree, whatever was guessed here.
                if let Some(why) = own.unsure {
                    return Err(refuse("tolerant.side-not-sure", why));
                }
                if solid.name.is_empty() {
                    solid.name = body_name(opened, index, true, dec);
                }
                solid.append(&own);
            }
        }
        if solid.faces().is_empty() {
            return Err(refuse("tolerant.open", "the file holds no solid"));
        }
        // A face with a pole is written in two, along lines through its
        // poles that bound nothing. Opened, it is one face again, with the
        // names of both.
        outline::rejoin(&mut solid, true)?;
        // What a file holds is given, and a copy of it that is only moved
        // is judged by its motion.
        let copies = Some(vec![(std::sync::Arc::new(solid.clone()), STILL)]);
        Ok(Self {
            solid,
            kept: None,
            copies,
        })
    }

    /// Whether each place is on the face it is held to, to within `within`. `places`
    /// names faces as their file does, and each of them must be found.
    pub(crate) fn holds_faces(
        &self,
        places: &BTreeMap<String, Vec<[f64; 3]>>,
        within: f64,
    ) -> bool {
        let mut found = BTreeSet::new();
        for face in self.solid.faces() {
            for origin in &face.origins {
                let Role::Imported { key } = &origin.role else {
                    continue;
                };
                let Some(places) = places.get(key) else {
                    continue;
                };
                let off = |p: &[f64; 3]| face.surface.foot(*p, None).signed.abs() > within;
                if places.iter().any(off) {
                    return false;
                }
                found.insert(key);
            }
        }
        found.len() == places.len()
    }

    /// Reads an exact body of a model, with its faces' origins.
    pub fn of_model(model: &Model, body: BodyId, dec: &mut Decider) -> Result<Self, Refusal> {
        Ok(Self {
            solid: taken::taken(model, body, &|face| model.face_origins(face).to_vec(), dec)?,
            kept: None,
            copies: None,
        })
    }

    /// The body as it is held between two steps.
    pub fn store(&self, dec: &mut Decider) -> Result<StoredSolid, Refusal> {
        let (model, body) = write::stored(&self.solid, dec)?;
        Ok(StoredSolid {
            model,
            body,
            kept: self.kept.clone(),
        })
    }

    /// Reads a body that was refitted from one within a tolerance, and measures every edge
    /// and corner of it against its faces.
    pub fn of_refitted(model: &Model, body: BodyId, dec: &mut Decider) -> Result<Self, Refusal> {
        let mut read = Self::of_model(model, body, dec)?;
        read.solid.measure(&|_| true, dec)?;
        Ok(read)
    }

    /// The body as one of a model, with its faces' origins: every use on a face that is
    /// not flat has its path there, and every edge its range.
    pub fn to_model(&self, dec: &mut Decider) -> Result<(Model, BodyId), Refusal> {
        write::body(&self.solid, dec)
    }

    /// The body under another name, for its solid and its product. An empty name leaves
    /// it as it is. The file that it was judged in holds the name it had.
    #[must_use]
    pub fn named(mut self, name: &str) -> Self {
        let name = solid::Name::both(name);
        if name != solid::Name::default() && name != self.solid.name {
            self.solid.name = name;
            self.kept = None;
        }
        self
    }

    /// The body as one that a result is made from.
    fn input(&self) -> gate::Input<'_> {
        gate::Input {
            solid: &self.solid,
            file: self.kept.as_deref(),
        }
    }

    /// [`Self::of_model`] for a body admitted within `within` millimetres:
    /// it states no more than that, unless an edge or a corner of it is wider.
    pub fn of_model_within(
        model: &Model,
        body: BodyId,
        within: &Rational,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        let edges = model.edges_of_body(body).into_iter();
        let corners = model.vertices_of_body(body).into_iter();
        let most = edges
            .filter_map(|edge| model.edge(edge).tolerance.as_ref())
            .chain(corners.filter_map(|corner| model.vertex(corner).tolerance.as_ref()))
            .map(|tolerance| tolerance.mm())
            .fold(within, |most, own| most.max(own))
            .to_f64_nearest();
        let origin = |face| model.face_origins(face).to_vec();
        Ok(Self {
            solid: taken::taken_within(model, body, &origin, most, dec)?,
            kept: None,
            copies: None,
        })
    }

    /// A drill's shape from a point along a direction. `None` where the
    /// bands have no length.
    /// The flat it starts with carries `start`.
    pub fn drill(
        point: [f64; 3],
        direction: [f64; 3],
        bands: &[DrillBand],
        start: &[Origin],
    ) -> Option<Self> {
        let mut solid = drill::solid(point, direction, bands)?;
        solid.faces_mut()[0].origins = start.to_vec();
        Some(Self {
            solid,
            kept: None,
            copies: None,
        })
    }

    /// Takes a name from every face with both of two names that has nothing
    /// on that name's side of a plane: the first name's side is behind the
    /// plane, against its normal.
    pub fn name_sides(&mut self, point: [f64; 3], normal: [f64; 3], names: &[Origin; 2]) {
        let Some(n) = geom::unit(normal) else { return };
        let (_, edges, faces) = self.solid.lists_mut();
        for face in faces {
            if !names.iter().all(|name| face.origins.contains(name)) {
                continue;
            }
            // Room for the tolerance of the edges the face ends at.
            let mut room = 1e-6f64;
            let mut reach = [f64::INFINITY, f64::NEG_INFINITY];
            for u in face.loops.iter().flatten() {
                let e = &edges[u.edge];
                room = room.max(e.tol);
                for t in e.curve.samples(e.range) {
                    let h = geom::dot(geom::sub(e.curve.point(t), point), n);
                    reach = [reach[0].min(h), reach[1].max(h)];
                }
            }
            let sides = [reach[0] < -room, reach[1] > room];
            if sides[0] != sides[1] {
                let gone = &names[usize::from(sides[0])];
                face.origins.retain(|own| own != gone);
            }
        }
    }

    /// The image under a rotation or reflection, given by its rows, and a
    /// shift. `origin` names a copied face from its source's origin.
    pub fn placed(
        &self,
        rows: [[f64; 3]; 3],
        shift: [f64; 3],
        origin: &dyn Fn(&Origin) -> Origin,
    ) -> Self {
        let map = geom::Map { rows, shift };
        let mut solid = self.solid.placed(&map);
        for face in solid.faces_mut() {
            for own in &mut face.origins {
                *own = origin(own);
            }
        }
        // The motion after each motion the body had.
        let copies = self.sources().map(|parts| {
            parts
                .into_iter()
                .map(|(part, first)| {
                    let rows = map.rows.map(|row| {
                        std::array::from_fn(|k| (0..3).map(|i| row[i] * first.rows[i][k]).sum())
                    });
                    let shift = map.point(first.shift);
                    (part, geom::Map { rows, shift })
                })
                .collect()
        });
        Self {
            solid,
            kept: None,
            copies,
        }
    }

    /// The judged or opened bodies this one is copies of, each with its
    /// motion: itself where it was judged as it stands.
    fn sources(&self) -> Option<Vec<(std::sync::Arc<Solid>, geom::Map)>> {
        match (&self.copies, &self.kept) {
            (Some(copies), _) => Some(copies.clone()),
            (None, Some(_)) => Some(vec![(std::sync::Arc::new(self.solid.clone()), STILL)]),
            (None, None) => None,
        }
    }

    /// Joins another body: beside this one where the two are apart, and as
    /// their union where they meet.
    pub fn joined(&self, other: &Self, dec: &mut Decider) -> Result<Self, Refusal> {
        self.joined_all(std::slice::from_ref(other), dec)
    }

    /// Joins a row of bodies one after another, each beside what is there
    /// where the two are apart and as their union where they meet. The row is
    /// judged once, against this body and every body joined: what is written
    /// at the end is what is shown, and judging each union on the way would
    /// read the growing body back once for every body of the row.
    pub fn joined_all(&self, others: &[Self], dec: &mut Decider) -> Result<Self, Refusal> {
        let mut all = self.clone();
        all.kept = None;
        // Bodies set beside each other are the bodies they were.
        all.copies = std::iter::once(self)
            .chain(others)
            .map(Self::sources)
            .collect::<Option<Vec<_>>>()
            .map(|all| all.into_iter().flatten().collect());
        let mut met = false;
        for other in others {
            let bounds = [
                solid::Read::new(&all.solid, dec)?.bounds,
                solid::Read::new(&other.solid, dec)?.bounds,
            ];
            let reach = 1e-6 + all.solid.tolerance() + other.solid.tolerance();
            if bounds[0].grown(reach).meets(&bounds[1]) {
                all = all.boolean_unjudged(other, BooleanKind::Unite, dec)?;
                met = true;
            } else {
                all.solid.append(&other.solid);
            }
        }
        if met {
            let inputs: Vec<gate::Input<'_>> = std::iter::once(self)
                .chain(others)
                .map(Self::input)
                .collect();
            let (_, kept) = gate::judge(&inputs, BooleanKind::Unite, Some(&all.solid), dec)?;
            all.kept = kept.map(std::sync::Arc::new);
            all.copies = None;
        }
        Ok(all)
    }

    /// The least and greatest corner of the body.
    pub fn bounds(&self, dec: &mut Decider) -> Result<[[f64; 3]; 2], Refusal> {
        let b = solid::Read::new(&self.solid, dec)?.bounds;
        Ok([b.low, b.high])
    }

    /// The Boolean of two solids. The result is written, read back from the
    /// written bytes and judged against the two solids before it is given
    /// out ([`Self::judged_against`]).
    pub fn boolean(
        &self,
        tool: &Self,
        kind: BooleanKind,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        match self.boolean_judged(tool, kind, boolean::Corners::Held, dec) {
            // Loose corners were held back from where their faces meet, which may be
            // far along a contact. Faces that cross at a shallow angle meet as far
            // off and have their corner there, so where it changes anything the
            // Boolean is done once more with each corner at its meeting point.
            Err(refusal)
                if refusal.undecided().is_none()
                    && refusal.code != "tolerant.empty"
                    && boolean::corners_differ([&self.solid, &tool.solid]) =>
            {
                self.boolean_judged(tool, kind, boolean::Corners::Met, dec)
                    .map_err(|_| refusal)
            }
            answer => answer,
        }
    }

    /// [`Self::boolean`] with loose corners taken one way or the other.
    fn boolean_judged(
        &self,
        tool: &Self,
        kind: BooleanKind,
        corners: boolean::Corners,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        match self.boolean_by(tool, kind, corners, dec) {
            Ok(mut built) => {
                let (_, kept) =
                    gate::judge(&[self.input(), tool.input()], kind, Some(&built.solid), dec)?;
                built.kept = kept.map(std::sync::Arc::new);
                Ok(built)
            }
            Err(refusal) if refusal.code == "tolerant.empty" => {
                gate::judge(&[self.input(), tool.input()], kind, None, dec)?;
                Err(refusal)
            }
            Err(refusal) => Err(refusal),
        }
    }

    /// The Boolean as it is built, before it is judged. For measuring what
    /// the judgement finds and what it costs.
    #[doc(hidden)]
    pub fn boolean_unjudged(
        &self,
        tool: &Self,
        kind: BooleanKind,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        self.boolean_by(tool, kind, boolean::Corners::Held, dec)
    }

    fn boolean_by(
        &self,
        tool: &Self,
        kind: BooleanKind,
        corners: boolean::Corners,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        let mut solid = boolean::boolean_by([&self.solid, &tool.solid], kind, corners, dec)?;
        solid.name.clone_from(&self.solid.name);
        Ok(Self {
            solid,
            kept: None,
            copies: None,
        })
    }

    /// Judges this body as the Boolean of two others, trusting nothing of how
    /// it was built: it is written as STEP, the bytes are read back, and that
    /// body must have closed simple boundaries that meet only at shared
    /// corners, and be what the operation gives along lines placed from the
    /// two inputs. Returns how many edge pairs, points and lines were read.
    pub fn judged_against(
        &self,
        [target, tool]: [&Self; 2],
        kind: BooleanKind,
        dec: &mut Decider,
    ) -> Result<[usize; 3], Refusal> {
        let (judged, _) = gate::judge(
            &[target.input(), tool.input()],
            kind,
            Some(&self.solid),
            dec,
        )?;
        Ok([judged.pairs, judged.spots, judged.lines])
    }

    /// The body with its faces cut where another's cross them: the material stays, and
    /// faces it marks can be chosen apart afterwards.
    pub fn imprint(&self, tool: &Self, dec: &mut Decider) -> Result<Self, Refusal> {
        self.imprinted_by(tool, None, dec)
    }

    fn imprinted_by(
        &self,
        tool: &Self,
        only: Option<&[boolean::Marked]>,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        let Some(mut solid) = boolean::imprinted(&self.solid, &tool.solid, only, dec)? else {
            return Err(refuse(
                "imprint.no-contact",
                "no face of the body is crossed, so there is nothing to imprint",
            ));
        };
        solid.name.clone_from(&self.solid.name);
        let (_, kept) = gate::judge(&[self.input()], BooleanKind::Unite, Some(&solid), dec)?;
        Ok(Self {
            solid,
            kept: kept.map(std::sync::Arc::new),
            copies: None,
        })
    }

    /// The body with its faces cut where a sheet crosses them: the faces that are
    /// named, or all where none is.
    pub fn imprint_sheet(
        &self,
        sheet: &EditSheet,
        faces: &[FaceRef],
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        let tool = Self {
            solid: sheet.solid().clone(),
            kept: None,
            copies: None,
        };
        if faces.is_empty() {
            return self.imprint(&tool, dec);
        }
        let chosen = level::chosen(&solid::Read::new(&self.solid, dec)?, faces)?;
        self.imprint_only(&tool, &chosen, dec)
    }

    /// [`Self::imprint`], cutting only some of the faces.
    fn imprint_only(
        &self,
        tool: &Self,
        faces: &BTreeSet<usize>,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        let only: Vec<_> = faces
            .iter()
            .map(|&f| {
                let face = &self.solid.faces()[f];
                (std::sync::Arc::as_ptr(&face.surface), face.origins.clone())
            })
            .collect();
        self.imprinted_by(tool, Some(&only), dec)
    }

    /// A point of each flat face, and the way out of the body there.
    pub fn flat_faces(&self) -> impl Iterator<Item = PointAndWay> + '_ {
        self.solid.faces().iter().filter_map(|face| {
            let (point, out) = flat(&face.surface)?;
            Some((point, if face.same { out } else { out.map(|x| -x) }))
        })
    }

    /// A point of the one flat face that a pattern names, and the way out of the body
    /// there. `None` where that face is not flat.
    pub fn flat_face(&self, pattern: &OriginPattern) -> Result<Option<PointAndWay>, Refusal> {
        let mut named = self.solid.faces().iter().filter(|face| {
            let origins = face.origins.iter();
            origins.into_iter().any(|origin| pattern.matches(origin))
        });
        let (Some(face), None) = (named.next(), named.next()) else {
            return Err(refuse(
                "wrap.face",
                "the wrap's face pattern must match exactly one face of the body",
            ));
        };
        Ok(flat(&face.surface)
            .map(|(point, out)| (point, if face.same { out } else { out.map(|x| -x) })))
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
        self.blend_with(selection, blend, Extra::Plain, ordered, step, dec)
    }

    /// [`Self::blend`] for a round whose corners of three are closed with
    /// continuous curvature.
    pub fn blend_cornered(
        &self,
        selection: &EdgeSelection,
        radius: f64,
        corner: Corner,
        step: &StepId,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        let blend = Blend::Round(radius);
        self.blend_with(selection, blend, Extra::Corner(corner), false, step, dec)
    }

    /// [`Self::blend`] for a round whose radius changes along each edge.
    pub fn blend_laws(
        &self,
        asks: &[RadiusAsk],
        step: &StepId,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        let refs = asks.iter().map(|ask| ask.edge.clone()).collect();
        let widest = asks.iter().flat_map(|ask| ask.radii).fold(0.0, f64::max);
        let selection = EdgeSelection::Refs(refs);
        let blend = Blend::Round(widest);
        self.blend_with(&selection, blend, Extra::Laws(asks), false, step, dec)
    }

    fn blend_with(
        &self,
        selection: &EdgeSelection,
        blend: Blend,
        extra: Extra<'_>,
        ordered: bool,
        step: &StepId,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        let source = blend::whole_edges(&self.solid);
        let (mut solid, asked) =
            blend::blend(&source, selection, blend, extra, ordered, step, dec)?;
        solid.name.clone_from(&self.solid.name);
        let mut built = Self {
            solid,
            kept: None,
            copies: None,
        };
        // A round or a bevel is judged as it is written, as a Boolean's
        // result is: the faces it made, and every solid of the file. And the
        // body read back from the written bytes is held to what such a step
        // may change: nothing outside the wedges of the chosen edges.
        let (_, kept, back) =
            gate::judge_read(&[self.input()], BooleanKind::Unite, Some(&built.solid), dec)?;
        let made = back.as_ref().unwrap_or(&built.solid);
        wedge::judge(&source, made, &asked, dec)?;
        built.kept = kept.map(std::sync::Arc::new);
        Ok(built)
    }

    /// Hollows the body to a wall of one thickness: what lies within `wall` of
    /// the faces that are not `open` (RECIPE.md section 4.7). The wall is judged
    /// as the ordinary cut of the hollow out of the body.
    pub fn shell(
        &self,
        open: &[FaceRef],
        wall: f64,
        step: &StepId,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        if !(wall.is_finite() && wall > 0.0) {
            return Err(refuse(
                "distance.non-positive-thickness",
                "a wall needs a thickness above zero",
            ));
        }
        let mut given = self.solid.clone();
        level::joined(&mut given);
        let own = level::unseamed(&given);
        let read = solid::Read::new(&own, dec)?;
        let open = level::chosen(&read, open)?;
        if open.len() == own.faces().len() {
            return Err(refuse(
                "tolerant.empty",
                "every face is open, so no wall is left",
            ));
        }
        let kept = (0..own.faces().len()).map(|f| !open.contains(&f));
        let [hollow, mut round] = level::Level {
            kept: kept.collect(),
            read: &read,
            given: given.faces(),
            by: -wall,
            step,
            keeps: false,
        }
        .solid(dec)?;
        round.touches.clone_from(&self.solid.touches);
        round.name.clone_from(&self.solid.name);
        let parts = [self.input(), (&hollow).into()];
        let (_, kept) = gate::judge(&parts, BooleanKind::Subtract, Some(&round), dec)?;
        Ok(Self {
            solid: round,
            kept: kept.map(std::sync::Arc::new),
            copies: None,
        })
    }

    /// The body grown by a distance, or shrunk where it is negative: what lies
    /// within it of the body, or in the body clear of all outside it
    /// (RECIPE.md section 4.8).
    pub fn offset(&self, by: f64, step: &StepId, dec: &mut Decider) -> Result<Self, Refusal> {
        if by == 0.0 {
            return Ok(self.clone());
        }
        let mut given = self.solid.clone();
        level::joined(&mut given);
        let own = level::unseamed(&given);
        let read = solid::Read::new(&own, dec)?;
        let [mut solid, _] = level::Level {
            kept: vec![true; own.faces().len()],
            read: &read,
            given: given.faces(),
            by,
            step,
            keeps: true,
        }
        .solid(dec)?;
        solid.name.clone_from(&self.solid.name);
        let kept = gate::written(&solid, dec)?;
        Ok(Self {
            solid,
            kept: Some(std::sync::Arc::new(kept)),
            copies: None,
        })
    }

    /// The solid of a thickness on some flat faces, along their outward normals where
    /// `front` and into the body otherwise (RECIPE.md section 4.12).
    pub fn thicken(
        &self,
        faces: &[FaceRef],
        thickness: f64,
        front: bool,
        step: &StepId,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        let solid = thicken::thicken(&self.solid, faces, thickness, front, step, dec)?;
        let kept = gate::written(&solid, dec)?;
        Ok(Self {
            solid,
            kept: Some(std::sync::Arc::new(kept)),
            copies: None,
        })
    }

    /// Tilts the chosen walls about a neutral plane (RECIPE.md section 4.10). The
    /// faces beside them stay on their surfaces and end where the walls are now.
    /// Lumps that do not come to the neutral plane go, or those that hold none of
    /// the points in `keep`.
    pub fn draft(
        &self,
        faces: &[FaceRef],
        draft: &Draft,
        keep: Option<&[[f64; 3]]>,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        let solid = draft::draft(&self.solid, faces, draft, keep, dec)?;
        let kept = gate::written(&solid, dec)?;
        Ok(Self {
            solid,
            kept: Some(std::sync::Arc::new(kept)),
            copies: None,
        })
    }

    /// Moves a flat face by a distance along its outward normal, out of the
    /// material where that is above zero. The faces beside it stay on their
    /// surfaces, and roundings that touch it go along. `own` tells the face by
    /// an origin. A new wall beside the face is named by `step` and the edge it
    /// stands on. Returns the body and the origins of each of its faces that the
    /// move changed.
    ///
    /// A refusal has the code `direct.move-face`, but where the distance is zero
    /// or the work ran out. It says where the move stops and, where a shorter one
    /// has a result, how far it can go: the move by that distance is made and
    /// checked first.
    pub fn move_flat_face(
        &self,
        own: &dyn Fn(&Origin) -> bool,
        by: f64,
        step: &StepId,
        dec: &mut Decider,
    ) -> Result<(Self, Vec<Vec<Origin>>), Refusal> {
        let faces = self.solid.faces();
        let face = faces
            .iter()
            .position(|face| face.origins.iter().any(own))
            .ok_or_else(|| refuse(push::CODE, "the face is not on the body any more"))?;
        let given = push::Given::new(&self.solid, face, step, dec)?;
        // The one answer to whether a move has a result, for the move that was
        // asked for and for the one that a refusal offers.
        let whole = |by: f64, dec: &mut Decider| -> Result<Self, Refusal> {
            // Judged as it is written, as a round is: the faces it made, and
            // what of the body read back from the bytes is not as it was before.
            let judged = |mut solid: Solid, dec: &mut Decider| {
                solid.name.clone_from(&self.solid.name);
                let (_, kept, back) =
                    gate::judge_read(&[self.input()], BooleanKind::Unite, Some(&solid), dec)?;
                if let Some(back) = &back {
                    push::within(&self.solid, face, by, back, dec)?;
                }
                Ok(Self {
                    solid,
                    kept: kept.map(std::sync::Arc::new),
                    copies: None,
                })
            };
            given.moved(by, &judged, dec)
        };
        let start = current_operation_work().used;
        let built = whole(by, dec).map_err(|why| {
            let work = current_operation_work();
            if work.exhausted || ["direct.no-change", "numbers.deadline"].contains(&why.code) {
                return why;
            }
            let made = |by: f64, dec: &mut Decider| whole(by, dec).is_ok();
            given.limited(by, why, work.used - start, &made, dec)
        })?;
        let changed = push::changed(&self.solid, &built.solid)
            .into_iter()
            .map(|face| built.solid.faces()[face].origins.clone())
            .collect();
        Ok((built, changed))
    }

    /// Refuses a body that is not this one with a flat face moved, by what such
    /// a move may change: the face has to be in its new place, and nothing may
    /// differ outside the space that it and the roundings beside it pass.
    /// [`Self::move_flat_face`] asks this of what it makes; a body from
    /// elsewhere can be asked too.
    pub fn moved_within(
        &self,
        own: &dyn Fn(&Origin) -> bool,
        by: f64,
        result: &Self,
        dec: &mut Decider,
    ) -> Result<(), Refusal> {
        let mut faces = self.solid.faces().iter();
        let face = faces
            .position(|face| face.origins.iter().any(own))
            .ok_or_else(|| refuse(push::CODE, "the face is not on the body any more"))?;
        push::within(&self.solid, face, by, &result.solid, dec)
    }

    /// Refuses a body that is not this one with the chosen edges rounded or
    /// bevelled, by what such a step may change: only the wedge between each
    /// strip and the two faces beside its edge. [`Self::blend`] asks this of
    /// what it makes; a body from elsewhere can be asked too.
    pub fn blended_within(
        &self,
        selection: &EdgeSelection,
        blend: Blend,
        ordered: bool,
        result: &Self,
        dec: &mut Decider,
    ) -> Result<(), Refusal> {
        let source = blend::whole_edges(&self.solid);
        let asked = blend::asked(&source, selection, blend, ordered, dec)?;
        wedge::judge(&source, &result.solid, &asked, dec)
    }

    /// Where the body touches itself, or two of its lumps touch, without a
    /// shared edge: one point for each contact of two faces. The body or the
    /// gap has no thickness there.
    pub fn touches(&self) -> &[[f64; 3]] {
        &self.solid.touches
    }

    /// The parts of each line inside the body, as distances along it from its
    /// point. A line is a point and a direction. `None` for a line that grazes
    /// a face or meets an edge.
    #[allow(clippy::type_complexity)]
    pub fn spans_inside(
        &self,
        lines: &[[[f64; 3]; 2]],
        dec: &mut Decider,
    ) -> Result<Vec<Option<Vec<[f64; 2]>>>, Refusal> {
        let read = solid::Read::new(&self.solid, dec)?;
        lines
            .iter()
            .map(|[o, d]| read.spans_inside(*o, *d, dec))
            .collect()
    }

    /// What the body weighs, over its own faces, with an error that holds its
    /// tolerances ([`catallax_measure::weigh`]). `within` is the accuracy of the
    /// quadrature against the body's size.
    pub fn weigh(
        &self,
        within: f64,
        dec: &mut Decider,
    ) -> Result<catallax_measure::weigh::Weight, Refusal> {
        self.solid.weigh(within, dec)
    }

    /// How far the body may be from the part it stands for, in millimetres: its largest
    /// tolerance, or how far repair moved a corner of it where that is more.
    pub fn tolerance_mm(&self) -> f64 {
        self.solid.known_to()
    }

    /// The origins of each face.
    pub fn origins(&self) -> impl Iterator<Item = &[Origin]> {
        self.solid
            .faces()
            .iter()
            .map(|face| face.origins.as_slice())
    }

    /// The body as it is written, opened from the written bytes. The result of a step
    /// was written and opened when it was judged, and that file is given out.
    pub fn publish(&self, dec: &mut Decider) -> Result<Published, Refusal> {
        // Every file given out was judged. Where no judged operation made
        // the body as it stands, it is judged here as it is written: this is
        // the one way out, so no step can leave it out.
        let kept = match (&self.kept, &self.copies) {
            (Some(kept), _) => std::sync::Arc::clone(kept),
            (None, Some(parts)) => std::sync::Arc::new(gate::moved(&self.solid, parts, dec)?),
            (None, None) => std::sync::Arc::new(gate::written(&self.solid, dec)?),
        };
        let faces = kept.faces.iter();
        let origins = faces
            .map(|(id, face)| (format!("#{id}"), self.solid.faces()[*face].origins.clone()))
            .collect();
        Ok(Published {
            opened: std::sync::Arc::clone(&kept.opened),
            bytes: kept.bytes.clone(),
            origins,
            tolerance_mm: kept.tolerance_mm.clone(),
            // As the header spells it.
            rounding_mm: Rational::parse(&format!("{:?}", write::rounding(&self.solid)))
                .expect("a finite number"),
            touches: self.solid.touches.clone(),
        })
    }
}

impl Published {
    /// The same file with its points moved by `by` millimetres, opened as any file is.
    fn moved_out(self, by: [f64; 3], dec: &mut Decider) -> Result<Self, Refusal> {
        let bytes = catallax_step::move_measured_step(&self.bytes, by);
        let sha256 = crate::sha256_hex(&bytes);
        let step = StepId::new("part").expect("a step name");
        let opened = super::opened::open_step(&bytes, &sha256, &step, Default::default(), dec)
            .map_err(from_import)?;
        let sides = |opened: &OpenedStep| -> Vec<_> {
            (0..opened.bodies().len())
                .map(|k| (opened.kind(k), opened.unsure_side(k).is_some()))
                .collect()
        };
        if sides(&opened) != sides(&self.opened) {
            return Err(refuse(
                "tolerant.gate",
                "the written file of a body far from the origin does not open as the body is",
            ));
        }
        Ok(Self {
            opened: std::sync::Arc::new(opened),
            bytes,
            touches: self
                .touches
                .iter()
                .map(|p| std::array::from_fn(|i| p[i] + by[i]))
                .collect(),
            ..self
        })
    }
}

/// Writes a body that was measured within `within` millimetres, and opens it from the
/// written bytes. The file states no more than that, unless the body's own tolerances are
/// wider. The solid and its product get the name, and an empty one is `part`.
pub fn write_fitted(
    model: &Model,
    body: BodyId,
    name: &str,
    within: &Rational,
    dec: &mut Decider,
) -> Result<Published, Refusal> {
    EditSolid::of_model_within(model, body, within, dec)?
        .named(name)
        .publish(dec)
}

/// Writes one body of an opened file, a solid or an open sheet, and opens it from the
/// written bytes. The origin of each written face names the face of the source. The body
/// and its product keep the names they have there.
pub fn write_opened(
    opened: &OpenedStep,
    index: usize,
    dec: &mut Decider,
) -> Result<Published, Refusal> {
    let name = body_name(opened, index, true, dec);
    write_opened_as(opened, index, name, dec)
}

/// [`write_opened`] for a document, which has the products itself.
pub(crate) fn write_opened_part(
    opened: &OpenedStep,
    index: usize,
    dec: &mut Decider,
) -> Result<Published, Refusal> {
    let name = body_name(opened, index, false, dec);
    write_opened_as(opened, index, name, dec)
}

/// What the file calls one of its bodies. The product is looked for through the whole
/// file, and only where it is asked for.
fn body_name(opened: &OpenedStep, index: usize, product: bool, dec: &mut Decider) -> solid::Name {
    let found = || {
        let parsed = opened.parsed_source();
        let id = opened.source().bodies()[index].name().strip_prefix('#')?;
        Some((parsed, id.parse::<u64>().ok()?))
    };
    let Some((parsed, id)) = found() else {
        return solid::Name::default();
    };
    let graph = parsed.source_graph();
    let own = graph.get(&id).and_then(|entity| {
        let whole = entity.part("REPRESENTATION_ITEM");
        let first = whole.or_else(|| entity.parts.first().map(|(_, args)| args.as_slice()));
        crate::pmi::assembly_name(first?.first())
    });
    let product = product.then(|| opened.product_of(id, dec));
    solid::Name {
        solid: own.unwrap_or_default(),
        product: product.flatten().unwrap_or_default(),
    }
}

fn write_opened_as(
    opened: &OpenedStep,
    index: usize,
    name: solid::Name,
    dec: &mut Decider,
) -> Result<Published, Refusal> {
    let step = StepId::new("part").expect("a step name");
    let origin = |key: &str| {
        vec![Origin {
            step: step.clone(),
            role: Role::Imported { key: key.into() },
        }]
    };
    let sheet = opened.kind(index) == Some(BodyKind::Surface);
    // A body far from the origin is read, written and judged where its numbers hold it, as
    // it is weighed, and the finished file is moved out to where it stands.
    let home = opened.home(index, dec)?;
    let (from, at) = match &home {
        Some((_, near)) => (near.as_ref(), 0),
        None => (opened, index),
    };
    let (mut solid, _) = if sheet {
        whole_body(from, at, true, &origin, dec)?
    } else {
        opened_body_named(from, at, &origin, dec)?
    };
    if let Some(why) = solid.unsure {
        return Err(refuse("tolerant.side-not-sure", why));
    }
    outline::rejoin(&mut solid, true)?;
    solid.name = name;
    let copies = Some(vec![(std::sync::Arc::new(solid.clone()), STILL)]);
    let published = EditSolid {
        solid,
        kept: None,
        copies,
    }
    .publish(dec)?;
    match home {
        Some((off, _)) => published.moved_out(off, dec),
        None => Ok(published),
    }
}

/// How much more than its widest gap a result may state: its corners have a tenth of room.
const ROOM: f64 = 1.2;

/// The surfaces of a body's faces, to ask the way out of the body beside an edge.
#[derive(Debug)]
pub struct FaceNormals(BTreeMap<FaceId, (std::sync::Arc<geom::Surface>, bool)>);

impl FaceNormals {
    /// The way out of the body through a face, at a point of it or close beside. Where
    /// two faces lie on one surface with a crease between them, a point inside the face
    /// tells them apart and one on their edge does not.
    pub fn outward(&self, face: FaceId, p: [f64; 3]) -> Option<[f64; 3]> {
        let (surface, same) = self.0.get(&face)?;
        let n = surface.foot(p, None).normal;
        Some(if *same { n } else { n.map(|x| -x) })
    }

    /// The place of a face's surface nearest to a point, with the way out of the body there.
    /// `None` where the surface ends before it.
    pub fn nearest(&self, face: FaceId, p: [f64; 3]) -> Option<([f64; 3], [f64; 3])> {
        let (surface, same) = self.0.get(&face)?;
        let foot = surface.foot(p, None);
        let on = std::array::from_fn(|i| p[i] - foot.signed * foot.normal[i]);
        let out = foot.normal.map(|x| if *same { x } else { -x });
        (!foot.border).then_some((on, out))
    }
}

/// The face normals of a body.
pub fn face_normals(
    model: &Model,
    body: BodyId,
    dec: &mut Decider,
) -> Result<FaceNormals, Refusal> {
    let sheet = model.body(body).kind == BodyKind::Surface;
    let origin = |_| Vec::new();
    let (solid, _) = taken::taken_named(model, body, sheet, &origin, dec)?;
    // The faces are taken lump by lump and shell by shell.
    let lumps = model.body(body).lumps.iter();
    let shells = lumps.flat_map(|lump| model.lump(*lump).shells.iter());
    let faces = shells.flat_map(|shell| model.shell(*shell).faces.iter().copied());
    Ok(FaceNormals(
        faces
            .zip(solid.faces())
            .map(|(id, face)| (id, (face.surface.clone(), face.same)))
            .collect(),
    ))
}

/// What one body of an opened file weighs, over its own faces
/// ([`EditSolid::weigh`]), with the name of each face in the order of the weight's.
pub fn weigh_opened(
    opened: &OpenedStep,
    index: usize,
    within: f64,
    dec: &mut Decider,
) -> Result<(catallax_measure::weigh::Weight, Vec<String>), Refusal> {
    // A body far from the origin is weighed where its numbers hold it.
    if let Some((off, near)) = opened.home(index, dec)? {
        let (mut weight, names) = weigh_opened(&near, 0, within, dec)?;
        weight.move_by(off);
        return Ok((weight, names));
    }
    if let Some(side) = opened.unsure_side(index) {
        return Err(refuse("measure.side-not-sure", why(side)));
    }
    opened.weighed(
        index,
        within,
        |dec| weigh_body(opened, index, within, dec),
        dec,
    )
}

fn weigh_body(
    opened: &OpenedStep,
    index: usize,
    within: f64,
    dec: &mut Decider,
) -> Result<super::opened::Weighed, Refusal> {
    let names = std::cell::RefCell::new(Vec::new());
    let named = |name: &str| {
        names.borrow_mut().push(name.to_owned());
        Vec::new()
    };
    if opened.kind(index) != Some(BodyKind::Solid) {
        return Err(refuse(
            "tolerant.open",
            "the imported body is not a closed solid",
        ));
    }
    // The weight is kept, and the copies of the edges that it is read over are not.
    let filled = opened.followed_once(index, dec).map_err(from_import)?;
    let (mut solid, sources) = body_of(opened, index, &filled, false, &named, dec)?;
    // A file states one accuracy, and a result states its own widest gap. That is no
    // accuracy of the other edges, each of which was measured, nor of their faces. One
    // that no gap explains says how near the shapes are to what they stand for, and holds
    // for all of them.
    if let (Some(gaps), Some(found)) = (opened.gaps(index), opened.found(index)) {
        let widest = |gap: &EdgeGap, corner: Option<Gap>| {
            let faces = gap.faces.iter().map(|face| face.widest);
            let all = faces.chain(corner).map(|gap| gap.gap_mm);
            all.reduce(f64::max)
        };
        let most = gaps.iter().filter_map(|gap| widest(gap, gap.corner));
        let most = most.fold(0.0, f64::max);
        let stated = opened.stated_accuracy_mm();
        let stated = stated.map_or(0.0, |stated| stated.to_f64_nearest());
        if (most..=ROOM * most).contains(&stated) {
            let edges = &filled.edges;
            let own: BTreeMap<_, _> = edges.iter().map(|(_, edge)| edge).zip(gaps).collect();
            // How far repair took an edge is no gap any more, and counts still.
            let repaired = |gap: &EdgeGap| found.repaired.get(&gap.edge).copied();
            let floor = n::tolerance::floor_minimum_mm().to_f64_nearest();
            for (edge, source) in solid.edges_mut().iter_mut().zip(sources) {
                // A corner that is off counts at the corner.
                let Some(own) = own.get(&Some(source)) else {
                    continue;
                };
                if let Some(gap) = widest(own, None) {
                    let gap = gap.max(repaired(own).unwrap_or(floor)).max(floor);
                    edge.tol = edge.tol.min(1.1 * gap);
                }
            }
        }
    }
    let weight = solid.weigh(within, dec)?;
    Ok((weight, names.into_inner()))
}

/// What has to be turned on a body of a file for its marks to say where its faces lie.
/// `None` for a body that cannot be read as a solid.
///
/// A line written with a direction of few digits leaves its own corners, and may then
/// cross one that is as near to it as a slot to the edge above it. Its corners do not. So
/// where nothing sure can be said of a body, it is asked again with its lines between
/// their corners. Corners that pass each other on a circle are put right before anything
/// is asked, as the reader puts them: an arc that goes round once too often makes right
/// marks look wrong.
pub(crate) fn sides_of(
    body: &super::draft::Draft,
    parsed: &crate::geometry_source::ParsedStep,
    mm_per_unit: &Rational,
    angles: &crate::geometry_source::AngleUnit,
    dec: &mut Decider,
) -> Result<Option<sides::Sides>, super::Error> {
    let untangled = super::repair::untangled(body, parsed, mm_per_unit, dec)?;
    let body = untangled.as_ref().unwrap_or(body);
    let found = sides_as_drawn(body, parsed, mm_per_unit, angles, dec)?;
    if found.as_ref().is_some_and(|sides| sides.unsure.is_some()) {
        let mut straight = body.clone();
        if super::repair::straighten(&mut straight, dec)?
            && let Some(sides) = sides_as_drawn(&straight, parsed, mm_per_unit, angles, dec)?
            && sides.unsure.is_none()
        {
            return Ok(Some(sides::Sides {
                straight: true,
                ..sides
            }));
        }
    }
    Ok(found)
}

fn sides_as_drawn(
    body: &super::draft::Draft,
    parsed: &crate::geometry_source::ParsedStep,
    mm_per_unit: &Rational,
    angles: &crate::geometry_source::AngleUnit,
    dec: &mut Decider,
) -> Result<Option<sides::Sides>, super::Error> {
    let asked = super::filled::Asked {
        as_listed: true,
        ..super::filled::Asked::READ
    };
    let mut laid = super::filled::Laid::default();
    let own = super::filled::fill_on(parsed, mm_per_unit, angles, body, asked, &mut laid, dec);
    if own.is_ok() {
        parsed.laid().keep(&body.name, laid);
    }
    let found = own.and_then(|own| {
        let solid = taken::unsided(&own.model, own.body, dec)?;
        let solid = solid.at_home().0;
        let sides = sides::settle(&solid, dec)?;
        Ok(match other_halves(&own, &solid, &sides, dec)? {
            Some(other) => other,
            None => sides,
        })
    });
    match found {
        Ok(sides) => Ok(Some(sides)),
        Err(error) if super::native::control(&error) => Err(error),
        Err(_) => Ok(None),
    }
}

/// What has to be turned where the file means the other half of its turned profiles.
///
/// A closed profile that is its own mirror image across the axis gives every point twice,
/// once with each side out, and a file has no word for which half it means. Readers agree
/// on one, but a writer may have made the surface with the other: OpenCASCADE writes an egg
/// so that it turned from the top down. A sense that is right for the other half is no
/// wrong mark. So where the marks do not agree as they are read, and all of them do with
/// the other halves, those are meant. `None` where that is not so.
fn other_halves(
    own: &super::filled::Filled,
    solid: &Solid,
    sides: &sides::Sides,
    dec: &mut Decider,
) -> Result<Option<sides::Sides>, Refusal> {
    let agree = |sides: &sides::Sides| {
        sides.unsure.is_none() && sides.turns.iter().all(sides::Turn::is_none)
    };
    if agree(sides) {
        return Ok(None);
    }
    let geometry = own.model.geom();
    let halved = own.faces.iter().map(|(_, face)| {
        let form = geometry.surface_form(own.model.face(*face).surface, dec)?;
        let SurfaceForm::Revolved(profile, axis, Some([low, high])) = form else {
            return Ok(false);
        };
        let whole = SurfaceForm::Revolved(profile.clone(), *axis, None);
        let half = whole.half(super::stored::HALVES_MM, 0.5 * (low + high));
        Ok(half.is_some())
    });
    let halved = halved.collect::<Result<Vec<bool>, Refusal>>()?;
    if !halved.contains(&true) || halved.len() != solid.faces().len() {
        return Ok(None);
    }
    let mut other = solid.clone();
    for (face, halved) in other.faces_mut().iter_mut().zip(&halved) {
        face.same ^= halved;
    }
    let mut found = sides::settle(&other, dec)?;
    if !agree(&found) {
        return Ok(None);
    }
    for (turn, halved) in found.turns.iter_mut().zip(halved) {
        turn.normal = halved;
    }
    Ok(Some(found))
}

/// Takes one body of an opened file from the model, whichever way it was opened.
fn opened_body(
    opened: &OpenedStep,
    index: usize,
    origin: &dyn Fn(&str) -> Vec<Origin>,
    dec: &mut Decider,
) -> Result<Solid, Refusal> {
    opened_body_named(opened, index, origin, dec).map(|(solid, _)| solid)
}

/// [`opened_body`], and which edge of the model each edge is, or is a part of.
fn opened_body_named(
    opened: &OpenedStep,
    index: usize,
    origin: &dyn Fn(&str) -> Vec<Origin>,
    dec: &mut Decider,
) -> Result<(Solid, Vec<EdgeId>), Refusal> {
    if opened.kind(index) != Some(BodyKind::Solid) {
        return Err(refuse(
            "tolerant.open",
            "the imported body is not a closed solid",
        ));
    }
    whole_body(opened, index, false, origin, dec)
}

/// One body of an opened file, a solid or a `sheet`, with which edge of the model each
/// edge is, or is a part of.
fn whole_body(
    opened: &OpenedStep,
    index: usize,
    sheet: bool,
    origin: &dyn Fn(&str) -> Vec<Origin>,
    dec: &mut Decider,
) -> Result<(Solid, Vec<EdgeId>), Refusal> {
    let filled = opened.followed(index, dec).map_err(from_import)?;
    body_of(opened, index, filled, sheet, origin, dec)
}

/// [`whole_body`] of a body whose edges are followed on its faces.
fn body_of(
    opened: &OpenedStep,
    index: usize,
    filled: &super::filled::Filled,
    sheet: bool,
    origin: &dyn Fn(&str) -> Vec<Origin>,
    dec: &mut Decider,
) -> Result<(Solid, Vec<EdgeId>), Refusal> {
    let names: BTreeMap<_, _> = filled
        .faces
        .iter()
        .map(|(name, face)| (*face, name.as_str()))
        .collect();
    // The solid's faces come in the order they are named in.
    let order = std::cell::RefCell::new(Vec::new());
    let named = |face: FaceId| {
        order.borrow_mut().push(face);
        origin(names[&face])
    };
    let (mut solid, sources) = taken::taken_named(&filled.model, filled.body, sheet, &named, dec)?;
    let faces = filled.faces.iter().map(|(_, face)| *face);
    let moved: BTreeMap<FaceId, f64> = faces.zip(filled.moved.iter().copied()).collect();
    for (face, id) in solid.faces_mut().iter_mut().zip(order.into_inner()) {
        face.moved = moved[&id];
    }
    if sheet {
        // It bounds nothing, so neither side of it is material.
        return Ok((solid, sources));
    }
    solid.unsure = opened.unsure_side(index).map(why);
    // What opening the file did not look at is looked at here, as it was sewn.
    if opened.sides_unread(index) {
        let own = filled.model.faces_of_body(filled.body);
        let at = |face: usize| names[&own[face]];
        let look = |dec: &mut Decider| {
            let sides = sides::settle(&solid, dec)?;
            let named = |own: sides::Unsure| {
                crate::geometry_source::UnsureSide::named(at(own.face).into(), own).told()
            };
            Ok((sides.unsure.map(named), sides.turns))
        };
        let (unsure, turns) = opened.sides_as_sewn(index, look, dec)?;
        sides::put_right(&mut solid, &turns);
        solid.unsure = unsure;
    }
    Ok((solid, sources))
}

fn why(side: &crate::geometry_source::UnsureSide) -> String {
    side.told()
}

/// Face colours and layers by face name, and body names by position, for
/// [`write_iges`].
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct IgesAppearance {
    /// Colour and layer of each face, by its name in the opened body.
    pub faces: BTreeMap<String, FaceStyle>,
    /// Name of each body, by its place in the opened file.
    pub bodies: BTreeMap<usize, String>,
}

/// Writes every body of an opened file as IGES, with the widest of its stored
/// tolerances, its measured gaps and what repair moved as the file's resolution. The
/// geometry is written in binary64 as read, and the file says that its deviation is not
/// established.
pub fn write_iges<W: std::io::Write>(
    opened: &OpenedStep,
    appearance: &IgesAppearance,
    dec: &mut Decider,
    out: &mut W,
) -> Result<catallax_iges::IgesReport, catallax_iges::IgesError> {
    let step = StepId::new("part").expect("a step name");
    let origin = |key: &str| {
        vec![Origin {
            step: step.clone(),
            role: Role::Imported { key: key.into() },
        }]
    };
    let mut model = Model::new();
    let mut bodies = Vec::new();
    let mut looks = catallax_iges::IgesAppearance::default();
    for index in 0..opened.bodies().len() {
        let solid = opened_body(opened, index, &origin, dec)?;
        let added = iges::body(&mut model, &solid, dec)?;
        if let Some(name) = appearance.bodies.get(&index) {
            looks.bodies.insert(added.body, name.clone());
        }
        for face in added.faces {
            let first = model.face_origins(face).first();
            if let Some(Role::Imported { key }) = first.map(|origin| &origin.role)
                && let Some(style) = appearance.faces.get(key)
            {
                looks.faces.insert(face, style.clone());
            }
        }
        bodies.push(added.body);
    }
    let options = catallax_iges::IgesOptions::default();
    catallax_iges::write_iges_styled(&model, &bodies, &options, &looks, dec, out)
}
