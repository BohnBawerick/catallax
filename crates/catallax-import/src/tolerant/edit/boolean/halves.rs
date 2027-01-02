//! Parts a solid along an open sheet.
//!
//! The sheet's faces and the solid's are cut along each other as those of two
//! bodies are. The parts of the sheet in the material are the cut. The solid's
//! own faces fall into groups that only the cut parts, and a group lies on the
//! side of the sheet that its border runs along: where both go along one piece of
//! an edge the same way, they turn away from each other. So a sheet may go
//! through the solid any number of times, and a piece is told by what bounds it
//! and not by where it is.

use super::*;

/// The face of a side, by its region.
fn region_at(all: &[Region], face: usize, p: V) -> Option<usize> {
    let mut own = all.iter().enumerate().filter(|(_, r)| r.face == face);
    let (first, region) = own.next()?;
    let Some(chart) = &region.chart else {
        return Some(first);
    };
    let (piece, forward) = chart.seen(p)??;
    all.iter().position(|region| {
        let mut darts = region.loops.iter().flatten();
        region.face == face && darts.any(|d| d.piece == piece && d.forward == forward)
    })
}

/// The parts of a sheet that lie in the material of a body.
fn within(cuts: &Cuts<'_>, all: &[Region], dec: &mut Decider) -> Result<Vec<bool>, Refusal> {
    let [there, own] = &cuts.work.reads;
    let mut out = Vec::with_capacity(all.len());
    for region in all {
        let points = points_in(own, region);
        // Along a face of the body the sheet cuts nothing.
        let along = cuts.partners.get(&(1, region.face)).is_some_and(|others| {
            others.iter().any(|other| {
                let mut places = points.iter().map(|p| there.beside(*other, *p, CONTACT));
                places.find(|place| !matches!(place, Place::On(_))) == Some(Place::In)
            })
        });
        let mut told = along.then_some(false);
        let mut why = None;
        for p in points.iter().filter(|p| !on_boundary(there, **p)) {
            if told.is_some() {
                break;
            }
            if !there.bounds.grown(1e-6).holds(*p) {
                told = Some(false);
                break;
            }
            match there.contains(*p, dec) {
                Ok(inside) => told = Some(inside),
                Err(error) if error.code == "tolerant.side" => why = Some(error),
                Err(error) => return Err(error),
            }
        }
        out.push(told.ok_or_else(|| {
            why.unwrap_or_else(|| {
                refuse(
                    "tolerant.side",
                    "a part of the sheet is too thin to place in the body",
                )
            })
        })?);
    }
    Ok(out)
}

/// The two halves of a solid: what lies on the side that the sheet's normals
/// point to, and what lies on the other. Either may be empty.
///
/// A sheet with a border in the material parts nothing there
/// (`boolean.split-sheet-open`), a piece with the sheet on both of its sides is on
/// neither (`boolean.split-sheet-joins`), and so is a lump that the sheet does not
/// go through (`features.split-side`).
pub(in crate::tolerant::edit) fn halves(
    body: &Solid,
    sheet: &Solid,
    dec: &mut Decider,
) -> Result<[Solid; 2], Refusal> {
    let mut near: Vec<Vec<V>> = body.touches.iter().map(|p| vec![*p]).collect();
    let mut out = [Solid::default(), Solid::default()];
    for lump in super::super::write::parts(body, dec)? {
        let own = halves_of_lump(&lump, sheet, &mut near, dec)?;
        for (all, own) in out.iter_mut().zip(own) {
            if !own.faces.is_empty() {
                all.append(&own);
            }
        }
    }
    for half in &mut out {
        if !half.faces.is_empty() {
            touching(half, near.clone(), dec)?;
        }
    }
    Ok(out)
}

fn halves_of_lump(
    body: &Solid,
    sheet: &Solid,
    near: &mut Vec<Vec<V>>,
    dec: &mut Decider,
) -> Result<[Solid; 2], Refusal> {
    let beside = || {
        refuse(
            "features.split-side",
            "the sheet does not go through a piece of the body, so the piece is on neither side",
        )
    };
    let how = (false, Corners::Met);
    let mut cuts = cuts(body, sheet, None, (&[], &[]), how, near, dec)?.ok_or_else(beside)?;
    cuts.open = true;
    let mut new: Vec<Region> = Vec::new();
    for (face, across) in cuts.inner[1].iter().enumerate() {
        let across: Vec<usize> = across.iter().copied().collect();
        new.extend(cuts.regions(1, face, &across, dec)?);
    }
    let used = within(&cuts, &new, dec)?;
    let mut new: Vec<Region> = new
        .into_iter()
        .zip(used)
        .filter_map(|(region, used)| used.then_some(region))
        .collect();
    if new.is_empty() {
        return Err(beside());
    }
    let mut cut: BTreeMap<Dart, usize> = BTreeMap::new();
    for d in new.iter().flat_map(|region| region.loops.iter().flatten()) {
        *cut.entry(*d).or_default() += 1;
    }
    let other = |d: &Dart| Dart {
        piece: d.piece,
        forward: !d.forward,
    };
    let is_cut = |d: &Dart| cut.contains_key(d) || cut.contains_key(&other(d));
    // Only the cut parts a face. What else of the sheet meets it leaves no mark.
    let mut old: Vec<Region> = Vec::new();
    for (face, across) in cuts.inner[0].iter().enumerate() {
        let across: Vec<usize> = across
            .iter()
            .copied()
            .filter(|piece| {
                is_cut(&Dart {
                    piece: *piece,
                    forward: true,
                })
            })
            .collect();
        old.extend(cuts.regions(0, face, &across, dec)?);
    }
    let mut at: BTreeMap<Dart, usize> = BTreeMap::new();
    for (i, region) in old.iter().enumerate() {
        at.extend(region.loops.iter().flatten().map(|d| (*d, i)));
    }
    // A border of the cut that no face of the body has, and no other part of the
    // sheet, ends in the material.
    for (d, uses) in &cut {
        let shared = uses + cut.get(&other(d)).copied().unwrap_or(0) > 1;
        if !shared && !at.contains_key(d) && !at.contains_key(&other(d)) {
            let p = cuts.work.pieces[d.piece].middle();
            return Err(refuse(
                "boolean.split-sheet-open",
                format!(
                    "the sheet ends inside the body near ({:.4}, {:.4}, {:.4}), so it does not \
                     cut through",
                    p[0], p[1], p[2]
                ),
            ));
        }
    }
    // What hangs together without the cut.
    let mut group: Vec<usize> = (0..old.len()).collect();
    fn root(group: &mut [usize], mut i: usize) -> usize {
        while group[i] != i {
            catallax_numbers::tick();
            group[i] = group[group[i]];
            i = group[i];
        }
        i
    }
    for (d, i) in &at {
        if !is_cut(d)
            && let Some(j) = at.get(&other(d))
        {
            let (a, b) = (root(&mut group, *i), root(&mut group, *j));
            group[a.max(b)] = a.min(b);
        }
    }
    let group: Vec<usize> = (0..old.len()).map(|i| root(&mut group, i)).collect();
    // The front is number 0.
    let mut side: BTreeMap<usize, usize> = BTreeMap::new();
    for (d, i) in &at {
        for (d, own) in [(*d, 0), (other(d), 1)] {
            if cut.contains_key(&d) && *side.entry(group[*i]).or_insert(own) != own {
                let p = cuts.work.pieces[d.piece].middle();
                return Err(refuse(
                    "boolean.split-sheet-joins",
                    format!(
                        "the piece near ({:.4}, {:.4}, {:.4}) has the sheet on both of its sides",
                        p[0], p[1], p[2]
                    ),
                ));
            }
        }
    }
    hollows(&cuts, &old, &new, &group, &mut side, dec)?;
    let mut out = [cuts.edges(), cuts.edges()];
    for (region, group) in old.iter().zip(&group) {
        out[side[group]].faces.push(cuts.face(region));
    }
    for region in new.drain(..) {
        let face = cuts.face(&region);
        let mut turned = face.clone();
        turned.turn_over();
        out[0].faces.push(turned);
        out[1].faces.push(face);
    }
    for half in &mut out {
        finish(half, &[body, sheet], dec)?;
        tight(half, [body, sheet], &cuts.work)?;
    }
    Ok(out)
}

/// Finds the side of every group that no part of the cut touches: a hollow, whose
/// side is that of whatever a line from it through the material comes to first.
fn hollows(
    cuts: &Cuts<'_>,
    old: &[Region],
    new: &[Region],
    group: &[usize],
    side: &mut BTreeMap<usize, usize>,
    dec: &mut Decider,
) -> Result<(), Refusal> {
    let [own, sheet] = &cuts.work.reads;
    let all: BTreeSet<usize> = group.iter().copied().collect();
    loop {
        let left: Vec<usize> = (all.iter().copied())
            .filter(|group| !side.contains_key(group))
            .collect();
        if left.is_empty() {
            return Ok(());
        }
        let before = side.len();
        'groups: for one in left {
            for (i, region) in old.iter().enumerate().filter(|(i, _)| group[*i] == one) {
                debug_assert_eq!(group[i], one);
                for p in points_in(own, region).into_iter().take(4) {
                    let normal = own.normal(region.face, p);
                    for way in super::super::solid::rays() {
                        let way = if dot(way, normal) > 0.0 {
                            mul(way, -1.0)
                        } else {
                            way
                        };
                        if dot(way, normal) > -0.1 {
                            continue;
                        }
                        dec.charge_work(4)?;
                        let (Some(walls), Some(cut)) = (
                            own.passes(p, way, 1e-5, dec)?,
                            sheet.passes(p, way, 1e-5, dec)?,
                        ) else {
                            continue;
                        };
                        let cut = cut.iter().find(|pass| {
                            region_at(new, pass.face, along(p, way, pass.t)).is_some()
                        });
                        let Some(wall) = walls.first() else {
                            continue;
                        };
                        let found = match cut.filter(|pass| pass.t < wall.t) {
                            Some(pass) => Some(usize::from(pass.lean > 0.0)),
                            None => region_at(old, wall.face, along(p, way, wall.t))
                                .and_then(|there| side.get(&group[there]).copied()),
                        };
                        if let Some(found) = found {
                            side.insert(one, found);
                            continue 'groups;
                        }
                    }
                }
            }
        }
        if side.len() == before {
            return Err(refuse(
                "tolerant.side",
                "no line tells on which side of the sheet a hollow of the body is",
            ));
        }
    }
}
