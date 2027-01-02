//! Corners that pass each other on a circle, or the seam of their face.
//!
//! An arc runs from one corner to the other, and which of them comes first says whether
//! it is next to nothing or all but the whole circle. A corner written 0.003 mm off can
//! lie past a neighbour that is nearer than that, and the arc then goes round once too
//! often: a cone came out with twice its volume. The edges of such a corner say where it
//! is: they meet in one place. So where the arc between two corners and the one between
//! the places their edges meet in differ by a turn, the corners go to those places. So
//! does a corner that is nearer to the seam of a face than to its own place.

use std::collections::BTreeSet;

use super::super::*;
use catallax_shapes::binary64::Conic;
use catallax_shapes::binary64::vector::{self, V, along as add, cross, dot};

use super::{Places, ROUNDING};

fn near(p: &Vec3) -> V {
    p.each_ref().map(Rational::to_f64_nearest)
}
/// A direction with length one.
fn unit(a: V) -> V {
    vector::unit(a).unwrap_or(a)
}

/// How often a place is brought to each of the curves in turn.
const ROUNDS: usize = 40;

/// The curves of a file that a place is brought to.
const KINDS: [&str; 4] = ["LINE", "CIRCLE", "ELLIPSE", "HYPERBOLA"];

/// A curve that a place is easily brought to.
enum Track {
    Line {
        at: V,
        along: V,
    },
    Circle {
        at: V,
        axis: V,
        r: f64,
    },
    /// An ellipse or a hyperbola: its centre and the directions of its axes.
    Conic([V; 3], Conic),
}

impl Track {
    fn read(curve: &Curve) -> Option<Self> {
        let conic = |at: &Placement, own: Conic| {
            let x = unit(near(&at.ref_dir));
            let y = cross(unit(near(&at.axis)), x);
            Self::Conic([near(&at.origin), x, y], own)
        };
        let both = |a: &Rational, b: &Rational| [a, b].map(Rational::to_f64_nearest);
        match curve {
            Curve::Line(at, along) => Some(Self::Line {
                at: near(at),
                along: unit(near(along)),
            }),
            Curve::Circle(at, r) => Some(Self::Circle {
                at: near(&at.origin),
                axis: unit(near(&at.axis)),
                r: r.to_f64_nearest(),
            }),
            Curve::Ellipse(at, a, b) => Some(conic(at, Conic::Ellipse(both(a, b)))),
            Curve::Hyperbola(at, a, b) => Some(conic(at, Conic::Hyperbola(both(a, b)))),
            _ => None,
        }
    }

    /// The place on the curve that is nearest, for one that is near it.
    fn nearest(&self, p: V) -> V {
        match self {
            Self::Line { at, along } => add(*at, *along, dot(add(p, *at, -1.0), *along)),
            Self::Circle { at, axis, r } => {
                let w = add(p, *at, -1.0);
                let across = add(w, *axis, -dot(w, *axis));
                add(*at, unit(across), *r)
            }
            Self::Conic([o, x, y], own) => {
                let w = add(p, *o, -1.0);
                let [[a, b], ..] = own.jet(own.foot([dot(w, *x), dot(w, *y)]));
                add(add(*o, *x, a), *y, b)
            }
        }
    }

    /// Whether it is another circle or line in the same place.
    fn same(&self, other: &Self) -> bool {
        let one = |a: V, b: V| super::apart(a, b) <= ROUNDING;
        match (self, other) {
            (Self::Line { at, along }, Self::Line { along: way, .. }) => {
                one(cross(*along, *way), [0.0; 3]) && other.off(*at) <= ROUNDING
            }
            (
                Self::Circle { at, axis, r },
                Self::Circle {
                    at: o,
                    axis: z,
                    r: s,
                },
            ) => one(cross(*axis, *z), [0.0; 3]) && one(*at, *o) && (r - s).abs() <= ROUNDING,
            _ => false,
        }
    }

    /// How far a place is from the curve.
    fn off(&self, p: V) -> f64 {
        super::apart(p, self.nearest(p))
    }
}

/// Where the curves of a corner meet, beside where the file has it. `None` where they
/// meet nowhere near. One curve alone says nothing of a corner that is off it.
fn meeting(corner: V, tracks: &[Track]) -> Option<V> {
    let first = tracks.first()?;
    if tracks.iter().all(|track| track.same(first)) {
        return (first.off(corner) <= ROUNDING).then_some(corner);
    }
    let mut at = corner;
    for _ in 0..ROUNDS {
        for track in tracks {
            at = track.nearest(at);
        }
    }
    (at.iter().all(|v| v.is_finite()) && tracks.iter().all(|track| track.off(at) <= ROUNDING))
        .then_some(at)
}

/// The angle an arc goes through from one place to another.
fn sweep(circle: &Placement, forward: bool, [from, to]: [V; 2]) -> f64 {
    let (o, x) = (near(&circle.origin), unit(near(&circle.ref_dir)));
    let y = cross(unit(near(&circle.axis)), x);
    let angle = |p: V| {
        let w = add(p, o, -1.0);
        libm::atan2(dot(w, y), dot(w, x))
    };
    let turn = angle(to) - angle(from);
    let turn = if forward { turn } else { -turn };
    turn.rem_euclid(std::f64::consts::TAU)
}

/// A body's corners and where the edges of each meet.
struct Meetings<'b> {
    body: &'b Draft,
    corners: Vec<V>,
    limit: f64,
    /// The edges at each corner, once one is asked for.
    at: Vec<Vec<usize>>,
}

impl<'b> Meetings<'b> {
    fn new(body: &'b Draft) -> Self {
        let corners = body.vertices.iter();
        Self {
            body,
            corners: corners.map(|vertex| near(&vertex.source.point)).collect(),
            limit: body.options.maximum_mm.to_f64_nearest(),
            at: Vec::new(),
        }
    }

    /// Where the edges of a corner meet, if that is no further from it than a corner may
    /// move.
    fn of(&mut self, corner: usize, dec: &mut Decider) -> Result<Option<V>, Error> {
        if self.at.is_empty() {
            dec.charge_work(self.body.edges.len() as u64)?;
            self.at.resize(self.corners.len(), Vec::new());
            for (index, edge) in self.body.edges.iter().enumerate() {
                for vertex in edge.vertices {
                    self.at[vertex].push(index);
                }
            }
        }
        dec.charge_work(ROUNDS as u64)?;
        let mut tracks = Vec::new();
        for edge in &self.at[corner] {
            let curve = super::known(&self.body.edges[*edge].curve, &KINDS, dec)?;
            tracks.extend(curve.as_ref().and_then(Track::read));
        }
        let written = self.corners[corner];
        Ok(meeting(written, &tracks).filter(|met| super::apart(*met, written) <= self.limit))
    }

    /// Notes that a corner goes to a place, unless it is there.
    fn put(&self, places: &mut Places, corner: usize, place: V) {
        if super::apart(place, self.corners[corner]) <= ROUNDING {
            return;
        }
        let place = place.map(|v| Rational::from_f64_exact(v).expect("finite"));
        let far = super::distance(&place, &self.body.vertices[corner].source.point);
        let far = Rational::from_f64_exact(far).expect("a finite distance");
        places.insert(corner, (place, far));
    }
}

/// The corners that are on the wrong side of a neighbour, and where they go.
pub(super) fn passed(body: &Draft, dec: &mut Decider) -> Result<Places, Error> {
    let mut places = Places::new();
    let mut meetings = Meetings::new(body);
    let reach = 4.0 * meetings.limit;
    for edge in &body.edges {
        let [from, to] = edge.vertices;
        let written = [from, to].map(|vertex| meetings.corners[vertex]);
        if from == to || super::apart(written[0], written[1]) > reach {
            continue;
        }
        let Some(Curve::Circle(circle, _)) = super::known(&edge.curve, &["CIRCLE"], dec)? else {
            continue;
        };
        // Where only one of the two is known, nothing says on which side of the other it is.
        let (Some(first), Some(last)) = (meetings.of(from, dec)?, meetings.of(to, dec)?) else {
            continue;
        };
        let placed = [first, last];
        let turns = [written, placed].map(|ends| sweep(&circle, edge.curve_same_sense, ends));
        if (turns[0] - turns[1]).abs() > std::f64::consts::PI {
            meetings.put(&mut places, from, placed[0]);
            meetings.put(&mut places, to, placed[1]);
        }
    }
    // A seam is where the parameters of a face begin, and a corner past it is a whole turn
    // away from the others.
    for face in body.shells.iter().flat_map(|shell| &shell.faces) {
        let own: Vec<usize> = (face.loops.iter().flat_map(|bound| &bound.edges))
            .map(|usage| usage.edge)
            .collect();
        let mut seen = BTreeSet::new();
        for seam in own.iter().filter(|edge| !seen.insert(**edge)) {
            let ends = body.edges[*seam].vertices;
            let curve = super::known(&body.edges[*seam].curve, &KINDS, dec)?;
            let Some(seam) = curve.as_ref().and_then(Track::read) else {
                continue;
            };
            let corners: BTreeSet<usize> = (own.iter())
                .flat_map(|edge| body.edges[*edge].vertices)
                .filter(|vertex| !ends.contains(vertex))
                .collect();
            for corner in corners {
                catallax_numbers::tick();
                let written = meetings.corners[corner];
                if seam.off(written) > reach {
                    continue;
                }
                if let Some(met) = meetings.of(corner, dec)?
                    && seam.off(met) <= super::apart(met, written)
                {
                    meetings.put(&mut places, corner, met);
                }
            }
        }
    }
    // Beside corners that went to their place one that did not leaves an edge between them
    // askew. So all of them go.
    if !places.is_empty() {
        for corner in 0..body.vertices.len() {
            if let Some(met) = meetings.of(corner, dec)? {
                meetings.put(&mut places, corner, met);
            }
        }
    }
    Ok(places)
}
