//! Piece 2 of catallax: shapes.
//!
//! Exact geometric definitions (points, poses, analytic surfaces and curves,
//! intersection curves and vertices by definition), the write-once geometry
//! store with its fact book, and decisions about single objects.
//!
//! The contract is `docs/pieces/02-shapes.md`.

mod bezier_extrusion;
pub mod binary64;
mod bspline;
mod charted;
mod conic_arc;
mod curve;
/// Certified offsets of curves along a direction.
pub mod curve_offset;
/// Certified minimum-distance bounds on trimmed analytic carriers.
pub mod distance;
mod even;
mod float_vector;
pub mod form;
mod hulls;
mod independent;
mod intent;
mod isometry;
mod linear_fillet;
mod math;
mod mover;
mod oblique_draft;
mod offset;
mod offset_chart;
mod offset_sweep;
mod parallel;
mod point;
mod pose;
mod rational_atlas;
mod rational_patch;
mod rational_sheet;
mod rolling_envelope;
mod rolling_mitre;
mod rolling_pipe;
mod rolling_saddle;
mod rolling_sphere;
mod rolling_torus;
mod spline_fillet;
mod spline_revolution;
mod spline_surface;
/// Exact exchange spline data and finite-domain knot operations.
pub mod spline_tools;
mod store;
mod surface;
mod swept_region;
pub mod tessellation;
mod vector;

#[cfg(test)]
mod tests;
#[cfg(test)]
#[path = "../tests/support/work.rs"]
mod work_test;

pub use bezier_extrusion::{BezierExtrusion, restricted_controls};
pub use bspline::{
    BSplineCurve, BSplineCurveJet, BSplineJet, BSplineSurface, OffsetFit, PatchRow,
    SpanPolynomialEvaluator, SplineBoundary, SplineCurveParameter,
};
pub use charted::{
    ChartedCurve, ChartedSurface, ExtrudedSurface, Hyperbola, OffsetCurve, OffsetSurface, Parabola,
    RevolvedSurface, TorusInside,
};
pub use conic_arc::ConicArc;
/// An axis-aligned box in fractions: the low and the high end along x, y and z.
pub type RationalBox = [[catallax_numbers::Rational; 2]; 3];
pub use curve::{Circle, Curve, CurveKind, Ellipse, IntersectionCurve, Line, Ray};
pub use hulls::clear_by;
pub use isometry::Isometry;
pub use linear_fillet::LinearFillet;
pub use mover::Mover;
pub use oblique_draft::ObliqueDraft;
pub use offset::{EllipticOffsetDefinition, OffsetSide};
pub use offset_chart::EllipticOffsetChart;
pub use offset_sweep::{
    OffsetSweepProof, certify_convex_cubic_span, certify_elliptic_offset_sweep,
};
pub use point::{Meet, MeetOf, PointDef, Position};
pub use pose::{Pose, Rotation};
pub use rational_atlas::{
    AtlasChart, AtlasCrossing, AtlasSection, EnclosedCarrier, RationalAtlas, RevolutionChart,
};
pub use rational_patch::{
    AtlasPairMeeting, OffsetPatch, PairArc, PairCertificate, PairPoint, PairTracePiece,
    PatchPairBranch, PatchPairCurve, PatchPairIntersection, PatchPairSearch, PatchSectionBranch,
    RationalGridEmbedding, RationalPatch, RationalPatchGrid, RationalPatchSection, RowCrossing,
    SectionBranchApproximation, SectionCandidate, SectionHits, SectionModel, SectionSearch,
    SectionSurface, SectionTracePiece, SpanEquation,
};
pub use rolling_envelope::{
    BoundaryRow, ContactBandMoments, ContactMoments, EnvelopeGrid, JunctionSection, ParameterTable,
    ROLLING_ENVELOPE_TARGET_NM, RollingEnvelope, RollingEnvelopeDefinition, SectionSecondMoments,
    SectorSecondMoments,
};
pub use rolling_mitre::RollingMitre;
pub use rolling_pipe::{PipeLaw, RollingPipe};
pub use rolling_saddle::{
    BallSide, ROLLING_SADDLE_TARGET_NM, RollingSaddle, RollingSaddleDefinition, SaddleLaw,
    SaddleRing,
};
pub use rolling_sphere::{ROLLING_SPHERE_TARGET_NM, RollingSphere, RollingSphereDefinition};
pub use rolling_torus::{InscribedTorus, RollingTorus};
pub use spline_fillet::{
    CutCurve, DisplayCut, DisplayCutSample, FilletCut, FilletCutTrace, NumericalCornerPatch,
    NumericalCornerRun, NumericalFilletCorner, NumericalFilletCut, NumericalFilletSection,
    NumericalFilletSpine, NumericalFilletSupport, NumericalRadiusLaw, NumericalSpineNode,
    NumericalSplineFillet, NumericalSurfaceCut, RailBorder, RailSpan, SPLINE_FILLET_CLEARANCE,
    SPLINE_FILLET_CUT, SPLINE_FILLET_DEFINITION, SPLINE_FILLET_DEVIATION, SPLINE_FILLET_IRREGULAR,
    SPLINE_FILLET_RAIL_DOMAIN, SPLINE_FILLET_SPINE, SPLINE_FILLET_SUPPORT_SPANS,
    SPLINE_FILLET_TARGET_NM, SplineFillet, SplineFilletDefinition,
};
pub use spline_revolution::{SplineRevolution, turn, turn_knots};
pub use spline_surface::{SplinePointParameters, SplineSupport, SplineSurface};
pub use store::{
    Apart, Arena, CurveId, GeomJournal, GeomKey, GeomReads, GeomRemap, GeomStore, Handle, PointId,
    Side, SurfaceId,
};
pub use surface::{
    Cone, Cylinder, EllipticCylinder, ParamKind, Plane, Sphere, Surface, SurfaceKind, Torus,
    TorusSheet,
};
pub use swept_region::SweptRegion;
pub use vector::{Point3, RPoint3, RVector3, Vector3};
