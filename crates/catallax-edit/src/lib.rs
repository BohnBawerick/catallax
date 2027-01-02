//! The working copy of a solid in binary64 inside one edit, the meetings of its
//! faces, the cut within a tolerance, and the operations on it. It reads and writes
//! no file: `catallax-import` reads, writes and judges files and holds the handle
//! `EditSolid`.

mod chart;
pub mod check;
pub mod close;
pub mod cut;
pub mod draft;
pub mod face;
pub mod fitted;
pub mod geom;
pub mod hole;
pub mod hollow;
mod lists;
pub mod lumps;
pub mod meet;
pub mod outline;
mod profile;
pub mod round;
pub mod seam;
mod series;
pub mod sides;
pub mod solid;
pub mod swept;
