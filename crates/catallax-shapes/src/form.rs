//! Smooth closed bodies from a cage of flat four-sided faces.
//!
//! A cage is refined by Catmull and Clark's rules (E. Catmull and J. Clark,
//! "Recursively generated B-spline surfaces on arbitrary topological
//! meshes", Computer-Aided Design 10, 1978) and each of its faces becomes one
//! bicubic spline face by Peters' construction (J. Peters, "Patching
//! Catmull-Clark meshes", SIGGRAPH 2000, with its published modifications).
//! Away from the points where three, five or more faces meet the spline is
//! the limit of the refinement itself. Beside such a hard point the inner
//! control points move so that every face there has one tangent plane.
//!
//! - [`FormCage`] holds a cage and checks that it is legal.
//! - [`FormLayout`] holds what follows from the faces alone. It makes the
//!   spline faces from the points, in binary64 for drawing
//!   ([`FormLayout::surface`]) and in rational numbers for a solid
//!   ([`FormLayout::exact`]). Both run the same steps on the same numbers.
//!
//! `docs/RECIPE.md` section 4.28 states the rule. It belongs to version 1 of
//! the cage format: a change of shape needs a new version.

mod cage;
mod cross;
mod faces;
mod refine;

pub use cage::{CageEdge, CageFault, CageMirror, FormCage, MAX_CAGE_FACES, named};
pub use cross::{SkinCrossing, form_crossing, skin_crossing};
pub use faces::{ExactFace, FormFace, FormLayout, FormSurface};
