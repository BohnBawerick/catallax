//! What an edge with a tolerance has beside its curve: the part of the curve it
//! is, and its copy on each face.
//!
//! An exact edge needs neither. Its ends say where it runs, and its curve lies
//! on the surfaces of its faces. Where the curve lies only near them, the face
//! has a copy of its own, and the edge's tolerance says how far apart the two
//! may be (Jackson, "Boundary representation modelling with local tolerances",
//! 1995). A range is stored with [`Model::add_ranged_edge`] and a trace with
//! [`Model::add_traced_coedge`]. Both are kept beside the entities, as names
//! are, because only an entity with a tolerance has them.

use std::sync::Arc;

use catallax_numbers::{Decider, Rational, Refusal};
use catallax_shapes::binary64::{Knot, Strand};
use catallax_shapes::{BSplineCurve, Curve, Isometry, RPoint3, RVector3, Surface};

use crate::numerical::CopyTag;
use crate::{BodyId, Coedge, CoedgeId, Edge, EdgeId, Model};

/// How a trace runs over the edge's range.
#[derive(Clone, Debug, catallax_numbers::Transfer)]
pub enum TracePath {
    /// Straight and at an even pace, from the place at the low end of the
    /// edge's range to the one at its high end.
    Straight(Arc<[[Rational; 2]; 2]>),
    /// The first two coordinates of a curve at the edge's own parameter. The
    /// curve may reach past the range.
    Curve(BSplineCurve),
}

/// An edge drawn in the parameters of one of its faces, at the edge's own
/// parameter. One that passes the joint of a closed surface runs on past it, so
/// a place may lie outside the surface's first turn.
#[derive(Clone, Debug, catallax_numbers::Transfer)]
pub struct Trace {
    /// How it runs.
    pub path: TracePath,
    /// Which of the two copies was made from the other.
    pub tag: CopyTag,
}

/// A check that a body has passed. [`Model::check`] is run by every builder and
/// is not listed.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash, catallax_numbers::Transfer)]
pub enum BodyCheck {
    /// Its tolerances leave it a solid ([`Model::check_tolerances`]).
    Tolerances,
}

impl Trace {
    /// A copy that nothing says was made from the other.
    pub fn new(path: TracePath) -> Self {
        Self {
            path,
            tag: CopyTag::Independent,
        }
    }

    /// The place at a parameter of an edge with this range.
    pub fn place(&self, range: [f64; 2], t: f64, dec: &mut Decider) -> Result<[f64; 2], Refusal> {
        Ok(TraceForm::of(self, range, dec)?.at(t)[0])
    }

    /// The same copy on the image of its surface. A reflection turns the charts
    /// of some surfaces round ([`Surface::mirrored_parameters`]).
    pub(crate) fn moved(&self, surface: &Surface, map: &Isometry) -> Self {
        let turned = if map.reversing() {
            surface.mirrored_parameters()
        } else {
            [false; 2]
        };
        let path = match &self.path {
            path if turned == [false; 2] => path.clone(),
            TracePath::Straight(ends) => {
                TracePath::Straight(Arc::new(turned_ends(ends.as_ref().clone(), turned)))
            }
            TracePath::Curve(curve) => {
                let one = |on: bool| Rational::from_i64(i64::from(on));
                let normal = RVector3::new(one(turned[0]), one(turned[1]), Rational::zero());
                let mirror =
                    Isometry::reflection(&RPoint3::origin(), &normal).expect("one of the two axes");
                match mirror.curve(&Curve::BSpline(curve.clone())) {
                    Some(Curve::BSpline(curve)) => TracePath::Curve(curve),
                    _ => unreachable!("a spline moves to a spline"),
                }
            }
        };
        Self {
            path,
            tag: self.tag.clone(),
        }
    }
}

fn turned_ends(ends: crate::UseEnds, turned: [bool; 2]) -> crate::UseEnds {
    ends.map(|[u, v]| {
        [
            if turned[0] { -u } else { u },
            if turned[1] { -v } else { v },
        ]
    })
}

/// The two places on the image of their surface, as [`Trace::moved`] has a path.
pub(crate) fn moved_ends(
    ends: crate::UseEnds,
    surface: &Surface,
    map: &Isometry,
) -> crate::UseEnds {
    if map.reversing() {
        turned_ends(ends, surface.mirrored_parameters())
    } else {
        ends
    }
}

/// A trace in binary64, to be read at many places.
#[derive(Clone, Debug)]
pub enum TraceForm {
    /// Straight and at an even pace.
    Straight {
        /// The edge's range, the lower parameter first.
        range: [f64; 2],
        /// The places at its two ends.
        ends: [[f64; 2]; 2],
    },
    /// The first two coordinates of a curve at the edge's own parameter.
    Curve(Strand),
}

impl TraceForm {
    /// The trace of an edge with this range.
    pub fn of(trace: &Trace, range: [f64; 2], dec: &mut Decider) -> Result<Self, Refusal> {
        Ok(match &trace.path {
            TracePath::Straight(ends) => Self::Straight {
                range,
                ends: ends
                    .each_ref()
                    .map(|end| end.each_ref().map(Rational::to_f64_nearest)),
            },
            TracePath::Curve(curve) => Self::Curve(Strand::read(curve, dec)?),
        })
    }

    /// The place at the edge's parameter, and how it moves with it.
    pub fn at(&self, t: f64) -> [[f64; 2]; 2] {
        match self {
            Self::Straight {
                range: [low, high],
                ends: [a, b],
            } => {
                let way = [0, 1].map(|i| (b[i] - a[i]) / (high - low));
                // Each half from its own end, so that both ends are exact.
                let at = if t - low <= high - t {
                    [0, 1].map(|i| a[i] + way[i] * (t - low))
                } else {
                    [0, 1].map(|i| b[i] - way[i] * (high - t))
                };
                [at, way]
            }
            Self::Curve(strand) => {
                let jet = strand.slopes(t, Knot::Starts);
                [[jet.p[0], jet.p[1]], [jet.d[0][0], jet.d[0][1]]]
            }
        }
    }

    /// The parameters where it is not smooth.
    pub(crate) fn breaks(&self) -> Vec<f64> {
        match self {
            Self::Straight { .. } => Vec::new(),
            Self::Curve(strand) => strand.breaks(),
        }
    }
}

impl Model {
    /// Adds an edge that is the part of its curve between two parameters, the
    /// lower first. They are counted along the curve, whichever way the edge
    /// runs on it. On a curve that closes, the higher may be past the joint.
    pub fn add_ranged_edge(&mut self, edge: Edge, range: [Rational; 2]) -> EdgeId {
        let id = self.add_edge(edge);
        self.store_edge_range(id, range);
        id
    }

    /// Adds a coedge with the edge's copy on its face.
    pub fn add_traced_coedge(&mut self, coedge: Coedge, trace: Trace) -> CoedgeId {
        let id = self.add_coedge(coedge);
        self.store_trace(id, trace);
        id
    }

    /// The part of its curve an edge is, where it is stored.
    pub fn edge_range(&self, edge: EdgeId) -> Option<&[Rational; 2]> {
        self.edge(edge);
        self.edge_ranges.get(&edge).map(Arc::as_ref)
    }

    /// The edge's copy on the coedge's face, where it is stored.
    pub fn trace(&self, coedge: CoedgeId) -> Option<&Trace> {
        self.coedge(coedge);
        self.traces.get(&coedge).map(Arc::as_ref)
    }

    /// Records that a body has passed a check. Whoever records it has run it.
    pub fn record_check(&mut self, body: BodyId, check: BodyCheck) {
        self.note(|| crate::model::TopoOp::Check(body, check));
        self.body(body);
        let passed = self.body_checks.entry(body).or_default();
        if let Err(place) = passed.binary_search(&check) {
            passed.insert(place, check);
        }
    }

    /// The checks a body is recorded to have passed, in their order.
    pub fn passed_checks(&self, body: BodyId) -> &[BodyCheck] {
        self.body(body);
        self.read(|| crate::model::TopoRead::Checks(body));
        self.body_checks.get(&body).map_or(&[], Vec::as_slice)
    }

    /// Stores the range of an edge that was just added, or of one read from a
    /// record that had none.
    pub(crate) fn store_edge_range(&mut self, edge: EdgeId, range: [Rational; 2]) {
        assert!(range[0] < range[1], "an edge's range ascends");
        self.note(|| crate::model::TopoOp::Range(edge, range.clone()));
        self.edge_ranges.insert(edge, Arc::new(range));
    }

    /// Stores the trace of a coedge that was just added, or of one read from a
    /// record that had none.
    pub(crate) fn store_trace(&mut self, coedge: CoedgeId, trace: Trace) {
        self.note(|| crate::model::TopoOp::Trace(coedge, trace.clone()));
        self.traces.insert(coedge, Arc::new(trace));
    }
}
