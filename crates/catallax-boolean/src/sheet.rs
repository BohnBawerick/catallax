//! Split a solid by a sheet, a surface body, keeping every piece.
//!
//! The sheet and the target are imprinted on each other. A sheet piece
//! inside the target bounds two cells, one on each side, so it is used once
//! in each orientation. Each cut edge then has two target pieces and one
//! sheet piece, and orientation alone pairs them: in a closed oriented shell
//! the two uses of an edge run opposite ways, so the target piece pairs with
//! the orientation of the sheet piece whose use of the edge runs against its
//! own. No radial order or point classification against the sheet is
//! needed. Sewing then orients the shells and nests voids as for a boolean.

use std::collections::{BTreeMap, BTreeSet};

use catallax_numbers::{Answer, Decider, MarkLog};
use catallax_topology::{Body, BodyId, BodyKind, EdgeId, FaceId, Loop, Model, Sense};

use crate::geometry::refusal;
use crate::stages::{FaceClass, Selection};
use crate::{BooleanRefusal, Stage, StageRecord, StageReport, fit_marked, statistics_delta};

/// Which side of the sheet a piece of a split lies on.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Debug)]
pub enum SheetSide {
    /// The sheet's normal points into the piece: every sheet face on the
    /// piece's boundary faces into it.
    Front,
    /// The sheet's normal points out of the piece.
    Back,
    /// Sheet faces of both orientations bound the piece, as where a sheet
    /// winds round it.
    Both,
    /// No sheet face bounds the piece: the sheet misses it.
    Neither,
}

/// One piece of a split by a sheet.
#[derive(Clone, Debug)]
pub struct SheetPiece {
    /// The piece, a solid of one lump.
    pub body: BodyId,
    /// Which side of the sheet it lies on.
    pub side: SheetSide,
}

/// Every piece of a split by a sheet.
#[derive(Clone, Debug)]
pub struct SheetSplit {
    /// The pieces, in a fixed order.
    pub pieces: Vec<SheetPiece>,
    /// Marks of the split followed by those of both operands.
    pub marks: MarkLog,
    /// Stage records.
    pub report: StageReport,
}

fn refused(stage: Stage, code: &'static str, detail: &str) -> BooleanRefusal {
    BooleanRefusal {
        stage,
        refusal: refusal(code, detail),
    }
}

/// Each coedge of a face as its edge and the sense the face uses it in.
fn edge_uses(model: &Model, face: FaceId) -> Vec<(EdgeId, Sense)> {
    let mut uses = Vec::new();
    for &lp in &model.face(face).loops {
        if let Loop::Coedges(coedges) = model.loop_(lp) {
            for &coedge in coedges {
                let coedge = model.coedge(coedge);
                uses.push((coedge.edge, coedge.sense));
            }
        }
    }
    uses
}

fn flipped(sense: Sense) -> Sense {
    match sense {
        Sense::Same => Sense::Reversed,
        Sense::Reversed => Sense::Same,
    }
}

/// The direction a face used in `used` sense runs along an edge it stores
/// in `stored` sense.
fn running(stored: Sense, used: Sense) -> Sense {
    if used == Sense::Same {
        stored
    } else {
        flipped(stored)
    }
}

struct Cells {
    parents: Vec<usize>,
    fixed: crate::sewing::FixedPairs,
}

impl Cells {
    fn root(&mut self, mut i: usize) -> usize {
        while self.parents[i] != i {
            self.parents[i] = self.parents[self.parents[i]];
            i = self.parents[i];
        }
        i
    }
    fn link(&mut self, a: usize, b: usize, edge: EdgeId) {
        let (x, y) = (self.root(a), self.root(b));
        if x != y {
            self.parents[x] = y;
        }
        self.fixed.insert((a, edge), b);
        self.fixed.insert((b, edge), a);
    }
}

/// Adds every piece of a solid target cut by a sheet, a surface body, with
/// the side of the sheet each lies on.
///
/// The sheet must cut through: every edge of a sheet face inside the target
/// lies on the target's boundary or joins another sheet face inside it.
/// A sheet that ends inside the target refuses with
/// `boolean.split-sheet-open`, because a solid cannot hold a face with
/// material on both sides. A sheet that does not separate the material on
/// its two sides, as one cut across a ring, refuses with
/// `boolean.split-sheet-joins`. A sheet that meets the target only on its
/// boundary, or not at all, leaves the target whole as one piece on
/// neither side. Faces of the sheet inside the target become faces of the
/// pieces with the sheet face's origins; target faces keep theirs.
pub fn split_by_sheet(
    model: &mut Model,
    target: BodyId,
    sheet: BodyId,
    dec: &mut Decider,
) -> Result<SheetSplit, BooleanRefusal> {
    match model.body(target).kind {
        BodyKind::Solid => {}
        BodyKind::Empty => {
            return Ok(SheetSplit {
                pieces: Vec::new(),
                marks: model.body(target).marks.clone(),
                report: StageReport::default(),
            });
        }
        _ => {
            return Err(refused(
                Stage::Intersect,
                "boolean.not-solid",
                "split target is not solid",
            ));
        }
    }
    if model.body(sheet).kind != BodyKind::Surface {
        return Err(refused(
            Stage::Intersect,
            "boolean.split-tool",
            "a split by a sheet takes a surface body",
        ));
    }
    crate::split::exact_operands(model, [target, sheet])?;
    let [target, sheet] = crate::share_walls(model, [target, sheet], dec)?
        .map_or([target, sheet], |shared| shared.bodies);
    let mut operand_marks = model.body(target).marks.clone();
    operand_marks.extend(&model.body(sheet).marks);
    let mut report = StageReport::default();
    let mut marks = MarkLog::new();
    macro_rules! run {
        ($stage:expr, $operation:expr) => {{
            let before = dec.stats().clone();
            let answer = $operation.map_err(|refusal| BooleanRefusal {
                stage: $stage,
                refusal,
            })?;
            report.stages.push(StageRecord {
                stage: $stage,
                stats: statistics_delta(&before, dec.stats()),
                marks: answer.marks.len(),
            });
            marks.extend(&answer.marks);
            answer.value
        }};
    }
    let free = run!(
        Stage::Intersect,
        crate::graph::sheet_free_edges(model, target, sheet, dec).map(Answer::exact)
    );
    if free.meets_material {
        return Err(refused(
            Stage::Intersect,
            "boolean.split-sheet-open",
            "an edge of the sheet meets the target, so the sheet does not cut through",
        ));
    }
    let graph = run!(
        Stage::Intersect,
        crate::graph::sheet_section(model, target, sheet, None, dec)
    );
    let imprinted = run!(
        Stage::Imprint,
        crate::stages::imprint_for_boolean(model, &graph, dec, &mut None, None)
    );
    let target_faces = model.faces_of_body(target);
    let inside: Vec<FaceId> = run!(Stage::Classify, {
        let mut inside = Vec::new();
        let mut result = Ok(());
        for &piece in &imprinted.second {
            if imprinted.outside.contains(&piece) {
                continue;
            }
            let class = crate::stages::classify_piece(model, piece, target, &target_faces, dec);
            match class {
                Ok((FaceClass::Inside, _)) => inside.push(piece),
                Ok(_) => {}
                Err(error) => {
                    result = Err(error);
                    break;
                }
            }
        }
        result.map(|()| Answer::exact(inside))
    });
    let before = dec.stats().clone();
    // Selection indices: target pieces, then each inside sheet piece as it
    // is and reversed.
    let first = &imprinted.first;
    let node = |sheet_index: usize, used: Sense| {
        first.len() + 2 * sheet_index + usize::from(used == Sense::Reversed)
    };
    let mut cells = Cells {
        parents: (0..first.len() + 2 * inside.len()).collect(),
        fixed: BTreeMap::new(),
    };
    type Uses = (Vec<(usize, Sense)>, Vec<(usize, Sense)>);
    let mut by_edge: BTreeMap<EdgeId, Uses> = BTreeMap::new();
    for (index, &piece) in first.iter().enumerate() {
        for (edge, sense) in edge_uses(model, piece) {
            by_edge.entry(edge).or_default().0.push((index, sense));
        }
    }
    for (index, &piece) in inside.iter().enumerate() {
        for (edge, sense) in edge_uses(model, piece) {
            by_edge.entry(edge).or_default().1.push((index, sense));
        }
    }
    for (&edge, (targets, sheets)) in &by_edge {
        dec.charge_work(1).map_err(|refusal| BooleanRefusal {
            stage: Stage::Keep,
            refusal,
        })?;
        match (targets.as_slice(), sheets.as_slice()) {
            ([(p, ps), (q, qs)], []) => {
                if ps == qs {
                    return Err(refused(
                        Stage::Keep,
                        "boolean.split-sheet-ambiguous",
                        "two target pieces use an edge in the same sense",
                    ));
                }
                cells.link(*p, *q, edge);
            }
            ([(p, ps), (q, qs)], [(s, ss)]) => {
                if ps == qs {
                    return Err(refused(
                        Stage::Keep,
                        "boolean.split-sheet-ambiguous",
                        "two target pieces use an edge in the same sense",
                    ));
                }
                // The sheet piece's use must run against the target piece's.
                for (t, ts) in [(*p, *ps), (*q, *qs)] {
                    let used = if *ss == ts {
                        Sense::Reversed
                    } else {
                        Sense::Same
                    };
                    cells.link(t, node(*s, used), edge);
                }
            }
            ([], [(a, sa), (b, sb)]) if a != b => {
                for used in [Sense::Same, Sense::Reversed] {
                    let other = if running(*sb, Sense::Same) == running(*sa, used) {
                        Sense::Reversed
                    } else {
                        Sense::Same
                    };
                    cells.link(node(*a, used), node(*b, other), edge);
                }
            }
            ([], [_]) => {
                return Err(refused(
                    Stage::Keep,
                    "boolean.split-sheet-open",
                    "the sheet ends inside the target, so it does not cut through",
                ));
            }
            ([], []) => {}
            _ => {
                return Err(refused(
                    Stage::Keep,
                    "boolean.split-sheet-ambiguous",
                    "the sheet meets the target's boundary where more than one face of either meets",
                ));
            }
        }
    }
    for index in 0..inside.len() {
        if cells.root(node(index, Sense::Same)) == cells.root(node(index, Sense::Reversed)) {
            return Err(refused(
                Stage::Keep,
                "boolean.split-sheet-joins",
                "the material on the two sides of the sheet is one piece",
            ));
        }
    }
    let mut faces: Vec<(FaceId, Sense)> = first.iter().map(|&piece| (piece, Sense::Same)).collect();
    for &piece in &inside {
        faces.push((piece, Sense::Same));
        faces.push((piece, Sense::Reversed));
    }
    let selection = Selection {
        faces,
        coincident: BTreeMap::new(),
        intersection: false,
        marks: marks.clone(),
    };
    report.stages.push(StageRecord {
        stage: Stage::Keep,
        stats: statistics_delta(&before, dec.stats()),
        marks: 0,
    });
    let sources = crate::imprinting::ImprintSources {
        faces: selection
            .faces
            .iter()
            .map(|&(face, _)| (face, face))
            .collect(),
        edges: BTreeMap::new(),
    };
    let mut history = crate::SubtractionHistory::default();
    let mut sew_marks = marks.clone();
    sew_marks.extend(&operand_marks);
    let body = run!(
        Stage::Sew,
        crate::sewing::sew_cells(
            model,
            &imprinted.singular,
            &selection,
            &cells.fixed,
            sew_marks,
            (&sources, &mut history),
            dec,
        )
    );
    marks.extend(&operand_marks);
    let sheet_pieces: BTreeSet<FaceId> = inside.iter().copied().collect();
    let mut pieces = Vec::new();
    for lump in model.body(body).lumps.clone() {
        let mut front = false;
        let mut back = false;
        for &shell in &model.lump(lump).shells {
            for &face in &model.shell(shell).faces {
                let Some(sources) = history.faces.get(&face) else {
                    continue;
                };
                for source in sources {
                    if sheet_pieces.contains(source) {
                        if model.face(face).sense == model.face(*source).sense {
                            back = true;
                        } else {
                            front = true;
                        }
                    }
                }
            }
        }
        let side = match (front, back) {
            (true, false) => SheetSide::Front,
            (false, true) => SheetSide::Back,
            (true, true) => SheetSide::Both,
            (false, false) => SheetSide::Neither,
        };
        let piece = model.add_body(Body {
            kind: BodyKind::Solid,
            lumps: vec![lump],
            wires: Vec::new(),
            marks: marks.clone(),
        });
        let (piece, _) = fit_marked(model, piece, marks.clone());
        pieces.push(SheetPiece { body: piece, side });
    }
    Ok(SheetSplit {
        pieces,
        marks,
        report,
    })
}
