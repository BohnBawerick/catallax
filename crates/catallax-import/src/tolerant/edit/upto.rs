//! A profile swept until it comes to chosen faces of a solid.
//!
//! The sweep is what lies between the profile and the first place where each of
//! its lines comes to one of the faces (RECIPE.md section 4.1.2). The profile
//! comes here as a straight body that starts at it and goes on past the solid,
//! and that body is cut where it comes to the faces.
//!
//! - Faces in one plane cut it by the plane. That the faces hold all of the cut
//!   is asked afterwards, so a border of a face that runs along a wall of the
//!   sweep cuts nothing a second time.
//! - Any others are laid across it as they are and cut along its walls
//!   ([`super::boolean::arrange`]). A part of a wall stays where its line has not
//!   come to a face yet, and a part of a face where its line comes to it first.
//!
//! Both are judged as they are written. A curved end is held to the definition
//! by points beside every face of the file read back, which knows nothing of how
//! the sweep was cut.
//!
//! A line that comes to no chosen face has no end, and the sweep is refused with
//! `features.limit-missed`. Where the first face changes from one line to the
//! next beside it, over a border or a fold of the faces, the sweep would need a
//! wall that is part of none of them (`features.unsupported-curved-limit`).

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use catallax_numbers::{Decider, Refusal};
use catallax_recipe::{FaceRef, Origin, Role};

use super::EditSolid;
use super::boolean::{JOIN, Kind, Stay, arrange, boolean};
use super::gate;
use super::geom::{Frame, V, along, cross, dot, mul, sub, unit};
use super::level::chosen;
use super::roots;
use super::solid::{Place, Read, Solid, refuse};
use super::split::half_space;

/// A line starts this far on from the profile, in mm: a face that the profile
/// lies on is not in front of it.
const START: f64 = 1e-5;

const MISSED: &str = "features.limit-missed";
const FOLDED: &str = "features.unsupported-curved-limit";

fn missed(p: V) -> Refusal {
    refuse(
        MISSED,
        format!(
            "the profile goes past the chosen face near ({:.4}, {:.4}, {:.4})",
            p[0], p[1], p[2]
        ),
    )
}

/// The lines of a sweep and the faces that end them.
struct Lines<'a> {
    body: &'a Read<'a>,
    faces: Vec<usize>,
    /// The sweep as long as it was given.
    sweep: &'a Read<'a>,
    /// Its faces in the plane of the profile.
    starts: Vec<usize>,
    /// A point and the normal of that plane.
    plane: (V, V),
    way: V,
    /// The widest gap at a border of the chosen faces.
    loose: f64,
}

impl Lines<'_> {
    /// How far a place is from the plane of the profile, along the lines.
    fn time(&self, p: V) -> f64 {
        dot(sub(p, self.plane.0), self.plane.1) / dot(self.way, self.plane.1)
    }

    /// Where the line through a place comes to the chosen faces, from the
    /// profile on. `None` where it only touches one or meets a border.
    fn hits(&self, p: V, dec: &mut Decider) -> Result<Option<Vec<f64>>, Refusal> {
        let from = along(p, self.way, -self.time(p));
        let faces = self.faces.iter().copied();
        let found = self.body.passes_of(faces, from, self.way, START, dec)?;
        Ok(found.map(|passes| passes.iter().map(|pass| pass.t).collect()))
    }

    /// Lengths that are small on these bodies and wider than what is loose, the
    /// longest first.
    fn steps(&self) -> [f64; 3] {
        let size = self.sweep.bounds.size().min(self.body.bounds.size());
        [1e-3, 1e-4, 1e-5].map(|part| part * size + 4.0 * self.loose + 10.0 * JOIN)
    }

    /// How near a border of the chosen faces may come to a wall and be on it.
    fn beside(&self) -> f64 {
        10.0 * JOIN + 2.0 * self.loose
    }

    /// The borders of the chosen faces: the edges that no two of them share.
    fn borders(&self) -> BTreeSet<usize> {
        let mut uses: BTreeMap<usize, usize> = BTreeMap::new();
        for face in &self.faces {
            for u in self.body.solid.faces[*face].loops.iter().flatten() {
                *uses.entry(u.edge).or_default() += 1;
            }
        }
        let once = uses.into_iter().filter(|(_, count)| *count == 1);
        once.map(|(edge, _)| edge).collect()
    }

    /// Whether a place, moved along its line into the plane of the profile, is
    /// in the profile and clear of its outline.
    fn over(&self, p: V, clear: f64) -> bool {
        let q = along(p, self.way, -self.time(p));
        let mut starts = self.starts.iter();
        starts.any(|face| self.sweep.place(*face, q, clear) == Place::In)
    }

    /// Places on the borders of the chosen faces that are over the profile and
    /// clear of its outline: one of every run of a border between two walls of
    /// the sweep, and some along it. Only where a border goes through a wall does
    /// it come over the profile or leave it, however short it is there.
    fn over_profile(&self, dec: &mut Decider) -> Result<Vec<V>, Refusal> {
        let clear = self.beside();
        let mut out = Vec::new();
        for edge in self.borders() {
            dec.charge_work(4)?;
            let e = &self.body.solid.edges[edge];
            let bounds = self.body.chords[edge].bounds.grown(clear);
            let mut at = e.curve.samples(e.range);
            let mut cut = e.range.to_vec();
            for (face, wall) in self.sweep.solid.faces.iter().enumerate() {
                if self.starts.contains(&face) || !bounds.meets(&self.sweep.boxes[face]) {
                    continue;
                }
                for hit in roots::crossings(&e.curve, e.range, &wall.surface, JOIN, dec)? {
                    catallax_numbers::tick();
                    cut.extend(hit.over);
                }
            }
            cut.sort_by(f64::total_cmp);
            at.extend(cut.windows(2).map(|pair| 0.5 * (pair[0] + pair[1])));
            let places = at.into_iter().map(|t| e.curve.point(t));
            out.extend(places.filter(|p| self.time(*p) > START && self.over(*p, clear)));
        }
        Ok(out)
    }

    /// Refuses faces that do not end every line of the profile, and faces that
    /// end two lines beside each other at two places.
    fn all_end(&self, dec: &mut Decider) -> Result<(), Refusal> {
        for start in &self.starts {
            for p in self.sweep.points_in(*start) {
                if self.hits(p, dec)?.is_some_and(|hits| hits.is_empty()) {
                    return Err(missed(p));
                }
            }
        }
        let across = Frame::new(self.plane.0, self.way, None).expect("a unit direction");
        let mut fold: Option<V> = None;
        for p in self.over_profile(dec)? {
            // Beside a border that another part of the faces hides, every line
            // ends before it. The border may leave no more than a sliver of the
            // profile open, so the lines are read ever nearer to it.
            for step in self.steps() {
                let (mut told, mut open) = (false, false);
                for k in 0..8 {
                    let (sin, cos) =
                        libm::sincos(std::f64::consts::TAU * (f64::from(k) + 0.3) / 8.0);
                    let q = along(along(p, across.x, step * cos), across.y, step * sin);
                    if !self.over(q, JOIN) {
                        continue;
                    }
                    let Some(hits) = self.hits(q, dec)? else {
                        continue;
                    };
                    match hits.first() {
                        None => return Err(missed(q)),
                        Some(t) => open |= *t >= self.time(p) - 4.0 * step,
                    }
                    told = true;
                }
                if told && !open {
                    break;
                }
                fold = fold.or(open.then_some(p));
            }
        }
        // A line with no end says more than two that end apart.
        fold.map_or(Ok(()), |p| Err(folded(p)))
    }
}

fn folded(p: V) -> Refusal {
    refuse(
        FOLDED,
        format!(
            "the chosen face ends in front of the profile near ({:.4}, {:.4}, {:.4}), and \
             the lines beside it end elsewhere",
            p[0], p[1], p[2]
        ),
    )
}

/// The sweep up to faces in one plane.
fn flat(
    lines: &Lines<'_>,
    (point, normal): (V, V),
    end: &[Origin],
    dec: &mut Decider,
) -> Result<EditSolid, Refusal> {
    let lean = dot(normal, lines.way);
    if lean.abs() < 1e-9 {
        return Err(refuse(
            "features.limit-parallel",
            "the sweep runs along the chosen face and never comes to it",
        ));
    }
    let sweep = lines.sweep.solid;
    let near = lines.beside();
    let mut far = f64::NEG_INFINITY;
    for start in &lines.starts {
        for u in sweep.faces[*start].loops.iter().flatten() {
            let e = &sweep.edges[u.edge];
            for t in e.curve.samples(e.range) {
                catallax_numbers::tick();
                let p = e.curve.point(t);
                let ahead = dot(sub(point, p), normal) / lean;
                if ahead < -near {
                    return Err(missed(p));
                }
                far = far.max(ahead);
            }
        }
    }
    if far <= near {
        return Err(refuse(MISSED, "the profile lies on the chosen face"));
    }
    let before = mul(normal, -lean.signum());
    let mut block = half_space(point, before, &lines.sweep.bounds, end)?;
    // The end is the chosen faces, and may be as far from the part's own.
    let moved = lines
        .faces
        .iter()
        .map(|own| lines.body.solid.faces[*own].moved);
    let moved = moved.fold(0.0, f64::max);
    for face in &mut block.faces {
        face.moved = moved;
    }
    let solid = boolean(sweep, &block, Kind::Intersect, dec)?;
    let read = Read::new(&solid, dec)?;
    let ends: Vec<usize> = (0..solid.faces.len())
        .filter(|face| {
            let mut own = solid.faces[*face].origins.iter();
            own.any(|own| end.contains(own))
        })
        .collect();
    // No border of the faces runs through the end, and a point of each part of
    // the end is on one of them, so they hold all of it.
    if let Some(p) = lines.over_profile(dec)?.first() {
        return Err(missed(*p));
    }
    for face in &ends {
        let held = |p: &V| {
            let mut faces = lines.faces.iter();
            faces.any(|own| lines.body.beside(*own, *p, near) != Place::Out)
        };
        if let Some(p) = read.points_in(*face).into_iter().find(|p| !held(p)) {
            return Err(missed(p));
        }
    }
    let (_, kept) = gate::judge(&[sweep, &block], Kind::Intersect, Some(&solid), dec)?;
    drop(read);
    Ok(EditSolid {
        solid,
        kept: kept.map(Arc::new),
        copies: None,
    })
}

/// The sweep up to faces that are not in one plane.
fn curved(lines: &Lines<'_>, end: &[Origin], dec: &mut Decider) -> Result<EditSolid, Refusal> {
    lines.all_end(dec)?;
    let sweep = lines.sweep.solid;
    let own = sweep.faces.len();
    let mut limits = Solid {
        vertices: lines.body.solid.vertices.clone(),
        edges: lines.body.solid.edges.clone(),
        ..Solid::default()
    };
    for face in &lines.faces {
        let mut face = lines.body.solid.faces[*face].clone();
        face.origins = end.to_vec();
        face.body = 0;
        limits.faces.push(face);
    }
    limits.compact();
    // The end looks on along the lines. Which side of a face that is, is read
    // where the lines come to it first.
    let mut turned: BTreeSet<usize> = BTreeSet::new();
    for _ in 0..2 {
        let mut sheets = sweep.clone();
        sheets.append(&limits);
        for face in &turned {
            sheets.faces[*face].turn_over();
        }
        let mut wrong: BTreeSet<usize> = BTreeSet::new();
        let mut open: Option<V> = None;
        let mut stays = |face: usize, points: &[V], dec: &mut Decider| -> Result<Stay, Refusal> {
            for p in points {
                if face >= own {
                    let time = lines.time(*p);
                    if time <= START {
                        return Ok(Stay::Gone);
                    }
                    match lines.sweep.contains(*p, dec) {
                        Ok(true) => {}
                        Ok(false) => return Ok(Stay::Gone),
                        Err(refusal) if refusal.code == "tolerant.side" => continue,
                        Err(refusal) => return Err(refusal),
                    }
                    let Some(hits) = lines.hits(*p, dec)? else {
                        continue;
                    };
                    let near = 10.0 * JOIN + 2.0 * lines.loose;
                    if hits.first().is_none_or(|t| *t < time - near) {
                        return Ok(Stay::Gone);
                    }
                    let source = lines.faces[face - own];
                    let on = dot(lines.body.normal(source, *p), lines.way) > 0.0;
                    if on == turned.contains(&face) {
                        wrong.insert(face);
                    }
                    return Ok(Stay::Kept);
                }
                // A line in a wall may run into the border of a face that ends
                // where the wall is. One a little inside tells.
                let inward = mul(lines.sweep.normal(face, *p), -1.0);
                let start = lines.starts.contains(&face);
                let wall = dot(inward, lines.way).abs() < 1e-6;
                for by in lines.steps() {
                    catallax_numbers::tick();
                    let q = if wall { along(*p, inward, by) } else { *p };
                    let Some(hits) = lines.hits(q, dec)? else {
                        continue;
                    };
                    let stays = match hits.first() {
                        Some(t) => lines.time(q) < *t,
                        None => {
                            open = Some(q);
                            true
                        }
                    };
                    return Ok(if start || stays {
                        Stay::Kept
                    } else {
                        Stay::Gone
                    });
                }
            }
            Err(refuse(
                "tolerant.side",
                "a part of the sweep is too thin to place",
            ))
        };
        let apart = |a: usize, b: usize| (a < own) == (b < own);
        let made = arrange(&sheets, &apart, &BTreeMap::new(), &[], &[], &mut stays, dec);
        if let Some(p) = open {
            return Err(missed(p));
        }
        if !wrong.is_empty() && turned.is_empty() {
            turned = wrong;
            continue;
        }
        let made = made.map_err(|mut refusal| {
            if refusal.undecided().is_none() && refusal.code == "tolerant.section" {
                refusal.code = FOLDED;
            }
            refusal
        })?;
        let Some(made) = made else {
            return Err(refuse(MISSED, "nothing lies before the chosen face"));
        };
        let solid = made.solid;
        let (_, kept, back) = gate::judge_read(&[sweep], Kind::Unite, Some(&solid), dec)?;
        defined(lines, back.as_ref().unwrap_or(&solid), dec)?;
        return Ok(EditSolid {
            solid,
            kept: kept.map(Arc::new),
            copies: None,
        });
    }
    Err(refuse(
        FOLDED,
        "the lines of the sweep come to one face from both of its sides",
    ))
}

/// Holds a body to the definition of the sweep: a little to either side of each
/// of its faces, a place is in it where it is in the sweep as it was given and
/// its line has not come to a chosen face.
fn defined(lines: &Lines<'_>, made: &Solid, dec: &mut Decider) -> Result<(), Refusal> {
    let read = Read::new(made, dec)?;
    let inside = |read: &Read<'_>, p: V, dec: &mut Decider| match read.contains(p, dec) {
        Ok(inside) => Ok(Some(inside)),
        Err(refusal) if refusal.code == "tolerant.side" => Ok(None),
        Err(refusal) => Err(refusal),
    };
    for face in 0..made.faces.len() {
        let points = read.points_in(face);
        let mut told = [false; 2];
        // Nearer to the face where the body is too thin to step far from it.
        for (p, step) in lines
            .steps()
            .into_iter()
            .flat_map(|step| points.iter().take(6).map(move |p| (*p, step)))
        {
            if told == [true; 2] {
                break;
            }
            let normal = read.normal(face, p);
            for (told, by) in told.iter_mut().zip([-step, step]) {
                catallax_numbers::tick();
                let p = along(p, normal, by);
                let (Some(whole), Some(found)) =
                    (inside(lines.sweep, p, dec)?, inside(&read, p, dec)?)
                else {
                    continue;
                };
                // Outside the sweep it is nowhere, wherever its line ends.
                let wanted = if whole {
                    let time = lines.time(p);
                    let Some(hits) = lines.hits(p, dec)? else {
                        continue;
                    };
                    match hits.first() {
                        Some(t) if (t - time).abs() < 0.1 * step => continue,
                        Some(t) => time < *t,
                        None => false,
                    }
                } else {
                    false
                };
                if found != wanted {
                    return Err(refuse(
                        "tolerant.check",
                        format!(
                            "the sweep does not end where its lines first come to the chosen face \
                             near ({:.4}, {:.4}, {:.4})",
                            p[0], p[1], p[2]
                        ),
                    ));
                }
                *told = true;
            }
        }
        if told != [true; 2] {
            return Err(refuse(
                "tolerant.check",
                "a face of the sweep has no place beside it that tells whether it is right",
            ));
        }
    }
    read.charge(dec)
}

/// The plane that some faces share.
fn one_plane(body: &Read<'_>, faces: &[usize]) -> Option<(V, V)> {
    let first = body.solid.faces[*faces.first()?].surface.plane_frame()?;
    let near = |face: &usize| {
        let f = &body.solid.faces[*face];
        let within = 10.0 * JOIN + f.tol;
        f.surface.plane_frame().is_some_and(|own| {
            let mut edges = f.loops.iter().flatten().map(|u| &body.solid.edges[u.edge]);
            unit(cross(own.z, first.z)).is_none_or(|_| dot(own.z, first.z).abs() > 1.0 - 1e-12)
                && edges.all(|e| {
                    let off = dot(sub(e.curve.point(e.middle()), first.o), first.z);
                    off.abs() <= within + e.tol
                })
        })
    };
    faces[1..].iter().all(near).then_some((first.o, first.z))
}

impl EditSolid {
    /// A profile swept until it comes to the faces of this body that `limit`
    /// names. `sweep` is the profile swept along `way` past all of the body, and
    /// its faces in the plane of the profile have the role `start`. The faces
    /// that end the result carry `end`.
    pub fn sweep_up_to(
        &self,
        limit: &FaceRef,
        sweep: &Self,
        way: [f64; 3],
        end: &[Origin],
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        let body = Read::new(&self.solid, dec)?;
        let faces: Vec<usize> = chosen(&body, std::slice::from_ref(limit))?
            .into_iter()
            .collect();
        let whole = Read::new(&sweep.solid, dec)?;
        let starts: Vec<usize> = (0..sweep.solid.faces.len())
            .filter(|face| {
                let mut own = sweep.solid.faces[*face].origins.iter();
                own.any(|own| own.role == Role::Start)
            })
            .collect();
        let start = starts
            .first()
            .and_then(|face| sweep.solid.faces[*face].surface.plane_frame());
        let (Some(start), Some(way)) = (start, unit(way)) else {
            return Err(refuse(
                "extrude.zero-direction",
                "a sweep needs a flat profile and a direction",
            ));
        };
        let loose = faces
            .iter()
            .flat_map(|face| self.solid.faces[*face].loops.iter().flatten())
            .map(|u| self.solid.edges[u.edge].tol)
            .fold(0.0, f64::max);
        let lines = Lines {
            body: &body,
            plane: (start.o, start.z),
            faces,
            sweep: &whole,
            starts,
            way,
            loose,
        };
        let made = match one_plane(&body, &lines.faces) {
            Some(plane) => flat(&lines, plane, end, dec),
            None => curved(&lines, end, dec),
        };
        body.charge(dec)?;
        whole.charge(dec)?;
        made
    }
}
