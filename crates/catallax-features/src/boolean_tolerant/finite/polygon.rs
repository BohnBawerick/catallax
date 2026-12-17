//! Physical clipping of a directed rolling section. A loop is used as an
//! intersection of halfspaces only after every vertex is checked against
//! every supporting line. Loop parity then handles holes and disjoint islands.
use super::*;
use catallax_shapes::{Plane, RollingCover, RollingPlaneBranch, RollingPlaneRelation};

fn ambiguous(detail: &str) -> Refusal {
    refuse("boolean.tolerant-rolling-clip", detail)
}

struct Window {
    planes: Vec<Plane>,
    positive: Vec<bool>,
    loops: Vec<std::ops::Range<usize>>,
    caps: usize,
}

impl Window {
    fn new(model: &Model, face: FaceId, plane: &Plane, dec: &mut Decider) -> Result<Self, Refusal> {
        let mut window = Self {
            planes: Vec::new(),
            positive: Vec::new(),
            loops: Vec::new(),
            caps: 0,
        };
        for &boundary in &model.face(face).loops {
            let Loop::Coedges(uses) = model.loop_(boundary) else {
                return Err(ambiguous("point boundary on tool"));
            };
            let mut vertices = Vec::with_capacity(uses.len());
            for &id in uses {
                let c = model.coedge(id);
                let edge = model.edge(c.edge);
                let (Curve::Line(_), Some(start), Some(end)) =
                    (model.geom().curve(edge.curve), edge.start, edge.end)
                else {
                    return Err(ambiguous(
                        "a curved tool trim requires its own clipping equation",
                    ));
                };
                let v = model.vertex(if c.sense == Sense::Same { start } else { end });
                if edge.tolerance.is_some() || v.tolerance.is_some() {
                    return Err(ambiguous("uncertain linear boundary"));
                }
                vertices.push(model.geom().position(v.point));
            }
            let first = window.planes.len();
            for (i, p) in vertices.iter().enumerate() {
                let j = (i + 1) % vertices.len();
                let dir = vertices[j].minus(p);
                let normal = dir.cross(&plane.normal);
                let mut positive = None;
                for (k, point) in vertices.iter().enumerate() {
                    if k == i || k == j {
                        continue;
                    }
                    dec.charge_work(1)?;
                    let sign = clip::sign(&normal.dot(&point.minus(p)), dec)?;
                    if sign == Sign::Zero {
                        continue;
                    }
                    let side = sign == Sign::Positive;
                    if positive.replace(side).is_some_and(|known| known != side) {
                        return Err(ambiguous("a nonconvex trim needs a certified partition"));
                    }
                }
                window
                    .positive
                    .push(positive.ok_or_else(|| ambiguous("degenerate tool loop"))?);
                window.planes.push(Plane {
                    origin: p.clone(),
                    normal,
                    ref_dir: dir,
                });
            }
            window.loops.push(first..window.planes.len());
        }
        if window.loops.is_empty() {
            return Err(ambiguous("a planar tool has no boundary"));
        }
        window.caps = window.planes.len();
        Ok(window)
    }

    fn restrict_band(
        &mut self,
        body: &NumericalBody,
        source: &Provenance,
        face: &NumericalFace,
        strip: &RolledStrip,
    ) -> Result<(), Refusal> {
        let [row] = face.loops.as_slice() else {
            return Err(ambiguous("the rolling face is not one strip"));
        };
        let mut rails = [false; 2];
        for trim in row {
            let other = body
                .definition()
                .faces
                .iter()
                .find(|f| {
                    f.key != face.key && f.loops.iter().flatten().any(|t| t.edge == trim.edge)
                })
                .ok_or_else(|| ambiguous("a rolling boundary has no opposite use"))?;
            let &id = source
                .retained
                .get(&other.key)
                .ok_or_else(|| ambiguous("a rolling boundary needs its original support"))?;
            if let Some(side) = strip.source.faces.iter().position(|f| *f == id) {
                if rails[side]
                    || !trim
                        .uv
                        .iter()
                        .all(|uv| uv[1] == Rational::from_i64(side as i64))
                {
                    return Err(ambiguous(
                        "the rolling rail lacks an oriented parameter row",
                    ));
                }
                rails[side] = true;
                continue;
            }
            let cap = source.original.face(id);
            let Surface::Plane(plane) = source.original.geom().surface(cap.surface) else {
                return Err(ambiguous(
                    "a curved rolling cap needs a surface-pair restriction",
                ));
            };
            self.planes.push(plane.clone());
            self.positive.push(cap.sense == Sense::Reversed);
        }
        if !rails.into_iter().all(|b| b) || self.planes.len() != self.caps + 2 {
            return Err(ambiguous(
                "the two rolling rails and two caps are not identified",
            ));
        }
        Ok(())
    }

    fn inside(&self, signs: &[bool]) -> bool {
        let matches = |index: usize| signs[index] == self.positive[index];
        (self.caps..self.planes.len()).all(matches)
            && self
                .loops
                .iter()
                .fold(false, |parity, row| parity ^ row.clone().all(matches))
    }

    fn count_arcs(&self, branch: &RollingPlaneBranch) -> Result<usize, Refusal> {
        let initial = |relation: &RollingPlaneRelation| match relation {
            RollingPlaneRelation::Side(side) => *side,
            RollingPlaneRelation::Crossing { positive_after, .. } => !*positive_after,
        };
        let mut signs: Vec<_> = branch.pieces[0].relations.iter().map(initial).collect();
        let start = self.inside(&signs);
        let mut kept = start;
        let mut count = usize::from(start);
        for piece in &branch.pieces {
            let free = 1 - piece.dependent;
            let mut events = Vec::new();
            for (i, relation) in piece.relations.iter().enumerate() {
                if signs[i] != initial(relation) {
                    return Err(ambiguous("inconsistent halfspace across a station"));
                }
                if let RollingPlaneRelation::Crossing { uv, positive_after } = relation {
                    events.push((&uv[free], i, *positive_after));
                }
            }
            if events.len() > 1 {
                events.sort_by_key(|e| e.0);
                if events.windows(2).any(|pair| pair[0].0[1] >= pair[1].0[0]) {
                    return Err(ambiguous("boundary hits overlap at a tool edge or corner"));
                }
                if !piece.free_increasing {
                    events.reverse();
                }
            }
            for (_, i, side) in events {
                signs[i] = side;
                let inside = self.inside(&signs);
                if !kept && inside {
                    count += 1;
                }
                kept = inside;
            }
        }
        if branch.closed {
            if start
                && count == 1
                && !branch.pieces.iter().any(|piece| {
                    piece
                        .relations
                        .iter()
                        .any(|relation| matches!(relation, RollingPlaneRelation::Crossing { .. }))
                })
            {
                // A loop inside the tool face has no end for a trace to start
                // from.
                return Err(refuse(
                    "boolean.tolerant-section-loop",
                    "the band meets a tool face in a closed loop inside it",
                ));
            }
            if !branch.pieces[0].relations.iter().map(initial).eq(signs) {
                return Err(ambiguous(
                    "cyclic clipping did not return to its starting region",
                ));
            }
            if start && count > 1 {
                count -= 1;
            }
        }
        Ok(count)
    }
}

pub(super) struct Band<'a> {
    pub(super) body: &'a NumericalBody,
    pub(super) source: &'a Provenance,
    pub(super) face: &'a NumericalFace,
    pub(super) strip: &'a RolledStrip,
    pub(super) proof: &'a RollingCover,
}
impl Band<'_> {
    pub(super) fn clip(
        &self,
        model: &Model,
        id: FaceId,
        plane: &Plane,
        dec: &mut Decider,
    ) -> Result<usize, Refusal> {
        let mut window = Window::new(model, id, plane, dec)?;
        window.restrict_band(self.body, self.source, self.face, self.strip)?;
        let mut count = 0;
        for branch in self.proof.partition_plane(plane, &window.planes, dec)? {
            count += window.count_arcs(&branch)?;
        }
        Ok(count)
    }
}
