//! Every integration test of this crate in one program: each file is a module.
//! `python3 tools/checks/suites.py --write` writes the list.

// Several files share a helper by its path, and one is named like the file that uses it.
#![allow(clippy::duplicate_mod, clippy::module_inception)]

#[path = "boolean_face_thicken.rs"]
mod boolean_face_thicken;
#[path = "bored_shell.rs"]
mod bored_shell;
#[path = "chamfers.rs"]
mod chamfers;
#[path = "cone_distance.rs"]
mod cone_distance;
#[path = "curved_end_conditions.rs"]
mod curved_end_conditions;
#[path = "cylinder_distance.rs"]
mod cylinder_distance;
#[path = "import_revolution.rs"]
mod import_revolution;
#[path = "import_spline.rs"]
mod import_spline;
#[path = "import_step.rs"]
mod import_step;
#[path = "independent_steps.rs"]
mod independent_steps;
#[path = "nonconvex_shell.rs"]
mod nonconvex_shell;
#[path = "p3_field.rs"]
mod p3_field;
#[path = "p3_projection.rs"]
mod p3_projection;
#[path = "ring_fillet.rs"]
mod ring_fillet;
#[path = "sharp_thicken.rs"]
mod sharp_thicken;
