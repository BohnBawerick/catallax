//! Closing trim gaps on the written curves.
//!
//! A gap is a junction of a boundary where one piece ends and the next does
//! not start at the same point. Gap points that touch, with every piece end
//! at them anywhere in the component, form a cluster, and every end of a
//! cluster must move to one point. The candidates are the cluster's own
//! points and the meeting points of its line pieces. A candidate is feasible
//! when each end is either there already or belongs to a line through it, so
//! the line is extended or trimmed along itself and keeps its direction; no
//! other curve moves. Exactly one candidate must be feasible: with none, no
//! construction on the written curves closes the gap, and two are a choice
//! the file does not make.

use std::collections::{BTreeMap, BTreeSet};

use catallax_numbers::{Decider, Rational, Sign};

use super::{IgesEntityKind, IgesRepairOperation, Move, Region, dist2, junctions, root_bounds};
use crate::exact::{cross, dot, is_zero, rational_sqrt, sub};
use crate::iges_sew::Piece;
use crate::iges_source::SourcePatch;
use crate::{Curve, ImportRefusal, Vec3};

/// Why gaps were not closed.
pub(super) enum Unclosed {
    /// The work allowance or deadline ran out.
    Exhausted(ImportRefusal),
    /// No unique construction closes them.
    Refused(String),
}

/// One end of one piece: patch, boundary and piece indices, and whether it
/// is the piece's terminate end.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
struct End {
    patch: usize,
    boundary: usize,
    piece: usize,
    last: bool,
}

/// A piece's place (patch, boundary, piece) and its repaired form.
type Change = ((usize, usize, usize), Piece);

/// Distinct gap points, joined when a gap runs between them.
#[derive(Default)]
struct Points {
    points: Vec<Vec3>,
    index: BTreeMap<Vec3, usize>,
    parents: Vec<usize>,
}

impl Points {
    fn id(&mut self, p: &Vec3) -> usize {
        if let Some(&i) = self.index.get(p) {
            return i;
        }
        let i = self.points.len();
        self.points.push(p.clone());
        self.index.insert(p.clone(), i);
        self.parents.push(i);
        i
    }

    fn root(&mut self, mut i: usize) -> usize {
        while self.parents[i] != i {
            self.parents[i] = self.parents[self.parents[i]];
            i = self.parents[i];
        }
        i
    }

    fn join(&mut self, a: usize, b: usize) {
        let (a, b) = (self.root(a), self.root(b));
        self.parents[a.max(b)] = a.min(b);
    }

    /// The clusters, each in first-seen order, ordered by their first point.
    fn clusters(&mut self) -> Vec<Vec<Vec3>> {
        let mut groups: BTreeMap<usize, Vec<Vec3>> = BTreeMap::new();
        for i in 0..self.points.len() {
            let root = self.root(i);
            groups.entry(root).or_default().push(self.points[i].clone());
        }
        groups.into_values().collect()
    }
}

fn piece<'a>(patches: &'a [SourcePatch], end: &End) -> &'a Piece {
    let Ok(read) = &patches[end.patch].boundaries[end.boundary].read else {
        unreachable!("ends are taken from readable boundaries");
    };
    &read.pieces[end.piece]
}

/// The point where two lines meet, when they meet in one point.
fn meeting(a: &Piece, b: &Piece) -> Option<Vec3> {
    let (Curve::Line(..), Curve::Line(..)) = (&a.curve, &b.curve) else {
        return None;
    };
    let (da, db) = (sub(&a.end, &a.start), sub(&b.end, &b.start));
    let normal = cross(&da, &db);
    let gap = sub(&b.start, &a.start);
    if is_zero(&normal) || !dot(&gap, &normal).is_zero() {
        return None;
    }
    let s = &dot(&cross(&gap, &db), &normal) / &dot(&normal, &normal);
    Some(std::array::from_fn(|i| &a.start[i] + &(&da[i] * &s)))
}

/// The piece with its cluster ends moved to \`target\`, if its curve allows it:
/// \`None\` when it cannot reach, \`Some(None)\` when it does not move.
fn moved(old: &Piece, ends: &[bool], target: &Vec3) -> Option<Option<Piece>> {
    let start = if ends.contains(&false) {
        target
    } else {
        &old.start
    };
    let end = if ends.contains(&true) {
        target
    } else {
        &old.end
    };
    if *start == old.start && *end == old.end {
        return Some(None);
    }
    let Curve::Line(..) = &old.curve else {
        return None;
    };
    let direction = sub(&old.end, &old.start);
    let on_line = |p: &Vec3| is_zero(&cross(&sub(p, &old.start), &direction));
    let span = sub(end, start);
    if !on_line(start) || !on_line(end) || dot(&span, &direction).sign() != Sign::Positive {
        return None;
    }
    Some(Some(Piece {
        name: old.name.clone(),
        curve: Curve::Line(start.clone(), span),
        start: start.clone(),
        end: end.clone(),
    }))
}

/// Exact bounds of the square root of a squared distance.
fn length(d2: &Rational) -> (Rational, Rational) {
    match rational_sqrt(d2) {
        Some(r) => (r.clone(), r),
        None => root_bounds(d2),
    }
}

fn text(p: &Vec3) -> String {
    let c = super::coordinates(p);
    format!("({}, {}, {})", c[0], c[1], c[2])
}

/// Closes every trim gap of a component on its written curves, or says why
/// it cannot. Only \`candidate\` changes, and only on success.
pub(super) fn close(candidate: &mut [SourcePatch], dec: &Decider) -> Result<Vec<Move>, Unclosed> {
    let meter = || {
        dec.check_deadline()
            .map_err(|_| Unclosed::Exhausted(ImportRefusal::ResourceLimit))
    };
    let mut points = Points::default();
    let mut ends: Vec<(End, Vec3)> = Vec::new();
    for (p, patch) in candidate.iter().enumerate() {
        for (b, bound) in patch.boundaries.iter().enumerate() {
            let Ok(read) = &bound.read else { continue };
            for (i, piece) in read.pieces.iter().enumerate() {
                meter()?;
                for (last, at) in [(false, &piece.start), (true, &piece.end)] {
                    let end = End {
                        patch: p,
                        boundary: b,
                        piece: i,
                        last,
                    };
                    ends.push((end, at.clone()));
                }
            }
            for junction in junctions(&read.pieces) {
                meter()?;
                if junction.d2.is_zero() {
                    continue;
                }
                let (a, z) = (points.id(&junction.from), points.id(&junction.to));
                points.join(a, z);
            }
        }
    }
    let mut changes: BTreeMap<(usize, usize, usize), Piece> = BTreeMap::new();
    let mut moves = Vec::new();
    for cluster in points.clusters() {
        let at: BTreeSet<&Vec3> = cluster.iter().collect();
        let mut members: BTreeMap<(usize, usize, usize), Vec<bool>> = BTreeMap::new();
        for (end, point) in &ends {
            if at.contains(point) {
                members
                    .entry((end.patch, end.boundary, end.piece))
                    .or_default()
                    .push(end.last);
            }
        }
        let lines: Vec<&Piece> = members
            .keys()
            .map(|&(patch, boundary, index)| {
                piece(
                    candidate,
                    &End {
                        patch,
                        boundary,
                        piece: index,
                        last: false,
                    },
                )
            })
            .collect();
        let mut targets: BTreeSet<Vec3> = cluster.iter().cloned().collect();
        for (i, a) in lines.iter().enumerate() {
            for b in &lines[i + 1..] {
                meter()?;
                if let Some(p) = meeting(a, b) {
                    targets.insert(p);
                }
            }
        }
        let mut feasible: Vec<(Vec3, Vec<Change>)> = Vec::new();
        for target in targets {
            meter()?;
            let mut changed = Vec::new();
            let fits = members.iter().all(|(key, sides)| {
                let old = piece(
                    candidate,
                    &End {
                        patch: key.0,
                        boundary: key.1,
                        piece: key.2,
                        last: false,
                    },
                );
                match moved(old, sides, &target) {
                    None => false,
                    Some(None) => true,
                    Some(Some(new)) => {
                        changed.push((*key, new));
                        true
                    }
                }
            });
            if fits {
                feasible.push((target, changed));
            }
        }
        let first = text(&cluster[0]);
        let (target, changed) = match feasible.len() {
            1 => feasible.pop().expect("one"),
            0 => {
                return Err(Unclosed::Refused(format!(
                    "no point on the written curves closes the gap at {first}"
                )));
            }
            _ => {
                return Err(Unclosed::Refused(format!(
                    "the gap at {first} closes at {} or at {}, and the file does not choose",
                    text(&feasible[0].0),
                    text(&feasible[1].0)
                )));
            }
        };
        let faces = |keys: &mut dyn Iterator<Item = usize>| -> Vec<String> {
            let mut names: Vec<String> = keys.map(|p| candidate[p].key.clone()).collect();
            names.sort();
            names.dedup();
            names
        };
        for (key, new) in &changed {
            let old = piece(
                candidate,
                &End {
                    patch: key.0,
                    boundary: key.1,
                    piece: key.2,
                    last: false,
                },
            );
            let d2 = dist2(&old.start, &new.start).max(dist2(&old.end, &new.end));
            let (lower, upper) = length(&d2);
            moves.push(Move {
                operation: IgesRepairOperation::CloseTrimGaps,
                before: vec![old.name.clone()],
                after: vec![new.name.clone()],
                uses: vec![candidate[key.0].key.clone()],
                kind: IgesEntityKind::Edge,
                definition: "distance from the extended or trimmed piece to the written piece, on its own line".into(),
                reason: format!(
                    "{} stopped {} mm from {}, where the other pieces at the gap meet",
                    old.name,
                    super::up(&upper),
                    text(&target)
                ),
                lower,
                upper,
                region: Region::Piece(Box::new(new.clone())),
            });
        }
        for point in cluster.iter().filter(|p| **p != target) {
            let mut named: Vec<String> = Vec::new();
            let mut users = Vec::new();
            for (end, at) in &ends {
                if at == point {
                    named.push(format!(
                        "{}:{}",
                        piece(candidate, end).name,
                        if end.last { 2 } else { 1 }
                    ));
                    users.push(end.patch);
                }
            }
            named.sort();
            named.dedup();
            let (lower, upper) = length(&dist2(point, &target));
            moves.push(Move {
                operation: IgesRepairOperation::CloseTrimGaps,
                before: named.clone(),
                after: named,
                uses: faces(&mut users.into_iter()),
                kind: IgesEntityKind::Vertex,
                definition: "distance from the vertex to the written end points".into(),
                reason: format!("the gap at {} closed at {}", text(point), text(&target)),
                lower,
                upper,
                region: Region::Point(target.clone()),
            });
        }
        changes.extend(changed);
    }
    for ((p, b, i), new) in changes {
        if let Ok(read) = &mut candidate[p].boundaries[b].read {
            read.pieces[i] = new;
        }
    }
    Ok(moves)
}
