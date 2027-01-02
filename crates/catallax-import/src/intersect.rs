//! Exact self-intersection test for the planar faces of a recognised solid.
//!
//! Two faces intersect when their interiors share a positive-length segment that
//! is interior to at least one of them, or, if coplanar and facing the same way,
//! an area. Coplanar faces facing opposite ways touch and are allowed. Contact only
//! along boundaries, at a single point, or at a vertex is allowed. Everything is
//! rational arithmetic on the file's coordinates. Pairs with a curved surface or a
//! circular edge are decided by the `curved` module, after two spline faces are
//! tried against their control hulls by the `hull` module and faces that run
//! along or square to one axis against their outlines by the `prism` module.

use std::collections::BTreeSet;

use catallax_numbers::{Rational, Sign};

use crate::build::BuildRefusal;
use crate::exact::{cross, dot, is_zero, sub};
use crate::mesh::bvh::Bvh;
use crate::{Curve, Face, ImportRefusal, Placement, Solid, StepFile, Surface, Vec3};

#[derive(PartialEq, Eq, Clone, Copy, Debug)]
enum Loc {
    Out,
    Boundary,
    Interior,
}

/// A planar polygon face with holes: directed boundary segments in travel order,
/// interior on the left of the face normal.
struct Poly<'a> {
    name: &'a str,
    /// Outward normal, not normalised.
    normal: Vec3,
    point: Vec3,
    segments: Vec<(Vec3, Vec3)>,
    /// The segments' ends in binary64.
    near: Vec<[[f64; 3]; 2]>,
}

fn polygon_plane(face: &Face) -> Option<&Placement> {
    let Surface::Plane(p) = &face.surface else {
        return None;
    };
    // A plane with no boundary is unbounded; the engine path reports it.
    if face.loops.is_empty()
        || face
            .loops
            .iter()
            .flat_map(|bound| &bound.edges)
            .any(|e| !matches!(e.curve, Curve::Line(..)))
    {
        return None;
    }
    Some(p)
}

pub(crate) fn planar_incidence_error(face: &Face) -> Option<ImportRefusal> {
    let p = polygon_plane(face)?;
    for bound in &face.loops {
        for e in &bound.edges {
            // Point-location projects onto this carrier and requires incidence.
            for v in [&e.start, &e.end] {
                if !dot(&p.axis, &sub(&v.point, &p.origin)).is_zero() {
                    return Some(ImportRefusal::NotSolid {
                        detail: format!(
                            "vertex {} of edge {} does not lie exactly on face {}",
                            v.name, e.edge, face.name
                        ),
                        refusal: None,
                    });
                }
            }
        }
    }
    None
}

fn poly(face: &Face) -> Result<Option<Poly<'_>>, ImportRefusal> {
    let Some(p) = polygon_plane(face) else {
        return Ok(None);
    };
    if let Some(error) = planar_incidence_error(face) {
        return Err(error);
    }
    let mut segments = Vec::new();
    for bound in &face.loops {
        for e in &bound.edges {
            let travel = e.forward == bound.orientation;
            let (a, b) = (e.start.point.clone(), e.end.point.clone());
            segments.push(if travel { (a, b) } else { (b, a) });
        }
    }
    let normal = if face.same_sense {
        p.axis.clone()
    } else {
        p.axis.clone().map(|c| -c)
    };
    Ok(Some(Poly {
        name: &face.name,
        normal,
        point: p.origin.clone(),
        near: segments.iter().map(|(a, b)| [near(a), near(b)]).collect(),
        segments,
    }))
}

fn near(p: &Vec3) -> [f64; 3] {
    p.each_ref().map(Rational::to_f64_nearest)
}

/// Whether two numbers differ by more than binary64 can lose of them.
fn differ(a: f64, b: f64) -> bool {
    (a - b).abs() > 1e-12 * (1.0 + a.abs() + b.abs())
}

fn on_segment(m: &Vec3, a: &Vec3, b: &Vec3) -> bool {
    is_zero(&cross(&sub(m, a), &sub(b, a))) && dot(&sub(m, a), &sub(m, b)).sign() != Sign::Positive
}

/// Where a point of a polygon's plane lies. Binary64 sets aside the segments
/// that are clear of it; the rest are decided exactly.
fn locate(p: &Poly, m: &Vec3) -> Loc {
    let at = near(m);
    let beside = |[a, b]: &[[f64; 3]; 2]| {
        (0..3).all(|i| {
            let (low, high) = (a[i].min(b[i]), a[i].max(b[i]));
            !(at[i] < low && differ(at[i], low) || at[i] > high && differ(at[i], high))
        })
    };
    if p.segments
        .iter()
        .zip(&p.near)
        .any(|((a, b), near)| beside(near) && on_segment(m, a, b))
    {
        return Loc::Boundary;
    }
    // Drop the axis along which the normal is largest, then count crossings.
    let drop = (0..3)
        .max_by_key(|&i| p.normal[i].abs())
        .expect("three axes");
    let (u, v) = ((drop + 1) % 3, (drop + 2) % 3);
    let above = |exact: &Rational, near: f64| {
        if differ(near, at[v]) {
            near > at[v]
        } else {
            *exact > m[v]
        }
    };
    let mut inside = false;
    for ((a, b), [near_a, near_b]) in p.segments.iter().zip(&p.near) {
        if above(&a[v], near_a[v]) == above(&b[v], near_b[v]) {
            continue;
        }
        let (low, high) = (near_a[u].min(near_b[u]), near_a[u].max(near_b[u]));
        let left = if at[u] < low && differ(at[u], low) {
            true
        } else if at[u] > high && differ(at[u], high) {
            false
        } else {
            let slope = &(&m[v] - &a[v]) * &(&b[u] - &a[u]);
            m[u] < &a[u] + &(&slope / &(&b[v] - &a[v]))
        };
        if left {
            inside = !inside;
        }
    }
    if inside { Loc::Interior } else { Loc::Out }
}

fn at(a: &Vec3, d: &Vec3, t: &Rational) -> Vec3 {
    std::array::from_fn(|i| &a[i] + &(&d[i] * t))
}

fn half() -> Rational {
    Rational::from_ratio(1, 2).expect("nonzero")
}

/// A box in binary64.
type Box64 = ([f64; 3], [f64; 3]);

/// The smallest binary64 box, within a step of rounding, that holds these
/// points.
fn holding<'a>(points: impl IntoIterator<Item = &'a Vec3>) -> Option<Box64> {
    points.into_iter().fold(None, |held, point| {
        let near = point.each_ref().map(Rational::to_f64_nearest);
        let (low, high) = held.unwrap_or(([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]));
        Some((
            std::array::from_fn(|i| low[i].min(near[i].next_down())),
            std::array::from_fn(|i| high[i].max(near[i].next_up())),
        ))
    })
}

/// Which faces can meet, from a tree over their boxes. Faces whose boxes are
/// apart share no point, so a solid of many faces is not proved pair by pair.
struct Near {
    boxes: Vec<Option<Box64>>,
    tree: Bvh,
    /// The face of each box in the tree.
    boxed: Vec<usize>,
    /// The faces with no box, each of which may meet any other.
    loose: Vec<usize>,
}

impl Near {
    fn new(boxes: Vec<Option<Box64>>) -> Self {
        let (mut boxed, mut held, mut loose) = (Vec::new(), Vec::new(), Vec::new());
        // Two faces are proved whatever their boxes: there is nothing to save,
        // and the numerical admission counts what each such proof costs.
        let pair = boxes.len() <= 2;
        for (face, bounds) in boxes.iter().enumerate() {
            match bounds {
                Some(bounds) if !pair => {
                    boxed.push(face);
                    held.push(*bounds);
                }
                _ => loose.push(face),
            }
        }
        Self {
            boxes,
            tree: Bvh::new(held),
            boxed,
            loose,
        }
    }

    /// The faces after `i` that may meet it, in face order.
    fn after(&self, i: usize) -> Vec<usize> {
        let count = self.boxes.len();
        let Some(query) = self.boxes[i].as_ref().filter(|_| !self.boxed.is_empty()) else {
            return (i + 1..count).collect();
        };
        let mut found: Vec<usize> = self.loose.iter().copied().filter(|j| *j > i).collect();
        self.tree.query(query, |leaf| {
            let j = self.boxed[leaf as usize];
            if j > i {
                found.push(j);
            }
            true
        });
        found.sort_unstable();
        found
    }
}

/// Whether the two faces' interiors intersect.
fn faces_intersect(a: &Poly, b: &Poly) -> bool {
    #[cfg(test)]
    verdict_tests::PAIRS.set(verdict_tests::PAIRS.get() + 1);
    let n = cross(&a.normal, &b.normal);
    if is_zero(&n) {
        let coplanar = dot(&a.normal, &sub(&b.point, &a.point)).is_zero();
        // Faces on opposite sides of one plane touch; only faces looking the same
        // way overlap material.
        let same_way = dot(&a.normal, &b.normal).sign() == Sign::Positive;
        return coplanar && same_way && (coplanar_overlap(a, b) || coplanar_overlap(b, a));
    }
    let nn = dot(&n, &n);
    let (da, db) = (dot(&a.normal, &a.point), dot(&b.normal, &b.point));
    let (c1, c2) = (cross(&b.normal, &n), cross(&n, &a.normal));
    let p0: Vec3 = std::array::from_fn(|i| &(&(&da * &c1[i]) + &(&db * &c2[i])) / &nn);
    let param = |pt: &Vec3| &dot(&sub(pt, &p0), &n) / &nn;
    let mut ts: BTreeSet<Rational> = BTreeSet::new();
    for (poly, other) in [(a, b), (b, a)] {
        let d = dot(&other.normal, &other.point);
        for (s, e) in &poly.segments {
            let (ss, se) = (&dot(&other.normal, s) - &d, &dot(&other.normal, e) - &d);
            if ss.is_zero() && se.is_zero() {
                ts.insert(param(s));
                ts.insert(param(e));
            } else if ss.sign() != se.sign() || ss.is_zero() || se.is_zero() {
                let k = &ss / &(&ss - &se);
                ts.insert(param(&at(s, &sub(e, s), &k)));
            }
        }
    }
    let ts: Vec<Rational> = ts.into_iter().collect();
    ts.windows(2).any(|w| {
        let m = at(&p0, &n, &(&(&w[0] + &w[1]) * &half()));
        let (la, lb) = (locate(a, &m), locate(b, &m));
        la != Loc::Out && lb != Loc::Out && (la == Loc::Interior || lb == Loc::Interior)
    })
}

/// Pieces of `a`'s boundary, split where they meet `b`'s, that lie inside `b`'s
/// interior, or along a shared boundary with both interiors on the same side.
fn coplanar_overlap(a: &Poly, b: &Poly) -> bool {
    for (s, e) in &a.segments {
        let r = sub(e, s);
        let mut us: BTreeSet<Rational> = BTreeSet::new();
        us.insert(Rational::zero());
        us.insert(Rational::one());
        let rr = dot(&r, &r);
        for (c, d) in &b.segments {
            let q = sub(d, c);
            let rq = cross(&r, &q);
            if is_zero(&rq) {
                if is_zero(&cross(&sub(c, s), &r)) {
                    for pt in [c, d] {
                        let u = &dot(&sub(pt, s), &r) / &rr;
                        if u > Rational::zero() && u < Rational::one() {
                            us.insert(u);
                        }
                    }
                }
            } else {
                let den = dot(&rq, &rq);
                let cs = sub(c, s);
                let u = &dot(&cross(&cs, &q), &rq) / &den;
                let v = &dot(&cross(&cs, &r), &rq) / &den;
                if u > Rational::zero()
                    && u < Rational::one()
                    && v >= Rational::zero()
                    && v <= Rational::one()
                {
                    us.insert(u);
                }
            }
        }
        let us: Vec<Rational> = us.into_iter().collect();
        for w in us.windows(2) {
            let m = at(s, &r, &(&(&w[0] + &w[1]) * &half()));
            match locate(b, &m) {
                Loc::Interior => return true,
                Loc::Boundary => {
                    let Some((c, d)) = b.segments.iter().find(|(c, d)| on_segment(&m, c, d)) else {
                        continue;
                    };
                    let side_a = cross(&a.normal, &r);
                    let side_b = cross(&b.normal, &sub(d, c));
                    // Interiors on the same side of a shared piece overlap.
                    if is_zero(&cross(&r, &sub(d, c)))
                        && dot(&side_a, &side_b).sign() == Sign::Positive
                    {
                        return true;
                    }
                }
                Loc::Out => {}
            }
        }
    }
    false
}

/// Checks one solid. Planar polygon pairs are decided exactly here; any pair with a
/// curved surface or circular edge goes to the certified engine, after boxes that
/// are provably apart are set aside. An intersection found anywhere wins over a pair
/// that could not be decided.
pub(crate) fn check_solid(solid: &Solid) -> Result<(), ImportRefusal> {
    check_solid_with_scratch(solid, None)
}

pub(crate) fn check_solid_with_scratch(
    solid: &Solid,
    prepared: Option<crate::curved::Scratch>,
) -> Result<(), ImportRefusal> {
    check_faces(&solid.name, &solid.faces, prepared)
}

pub(crate) fn check_faces(
    name: &str,
    faces: &[Face],
    prepared: Option<crate::curved::Scratch>,
) -> Result<(), ImportRefusal> {
    check_faces_with_deadline(name, faces, prepared, None, true).map_err(|failure| *failure.error)
}

/// Checks one solid's faces, or gives the verdict an identical earlier check
/// of this opening reached. The default opening checks the same faces in up
/// to three stages: the file admission, the strict retry of a repaired body and
/// the retry after native admission. Each pair's exact proof is the same in
/// every stage, so a face list checked again is not proved again.
///
/// Only a whole solid's verdict reached without a spent allowance or a passed
/// deadline is kept. The numerical admission checks face pairs two at a time;
/// keeping their faces would hold a copy of every curved pair, and few later
/// checks ask for the same pair again. A verdict reused charges no work.
///
/// Unless `thorough`, the first pair that cannot be decided ends the check. A
/// caller that would only drop such a solid need not know whether another pair
/// crosses.
pub(crate) fn check_faces_with_deadline(
    name: &str,
    faces: &[Face],
    prepared: Option<crate::curved::Scratch>,
    deadline: Option<std::time::Instant>,
    thorough: bool,
) -> Result<(), BuildRefusal> {
    let deadline = crate::request::or_import(deadline);
    let built = prepared.is_some();
    if let Some(verdict) = verdicts::find(name, built, faces) {
        return verdict;
    }
    let prisms = crate::prism::Prisms::default();
    let mut prepared = prepared;
    let verdict = check_pairs(
        name,
        faces,
        prepared.as_mut(),
        Some(prisms),
        deadline,
        thorough,
    );
    if faces.len() > 2
        && (thorough || verdict.is_ok())
        && !catallax_numbers::current_operation_work().exhausted
        && deadline.is_none_or(|limit| std::time::Instant::now() < limit)
    {
        verdicts::keep(name, built, faces, &verdict);
    }
    verdict
}

pub(crate) fn check_pair_by_surfaces(
    name: &str,
    pair: &[Face; 2],
    solid: Option<(&mut crate::curved::Scratch, [usize; 2])>,
) -> Result<(), ImportRefusal> {
    let check = |scratch| {
        check_pairs(name, pair, scratch, None, None, true).map_err(|failure| *failure.error)
    };
    let Some((solid, at)) = solid else {
        return check(None);
    };
    let mut scratch = crate::curved::Scratch {
        model: std::mem::replace(&mut solid.model, catallax_topology::Model::new()),
        faces: at.map(|at| solid.faces[at]).to_vec(),
    };
    let verdict = check(Some(&mut scratch));
    solid.model = scratch.model;
    verdict
}

pub(crate) use verdicts::{
    Proved, Scope as Verdicts, aside as scope_of_its_own, passed, refuse, refused,
    scope as verdict_scope, trust,
};

/// Whole solids' exact verdicts kept for the length of one opening.
mod verdicts {
    use std::cell::RefCell;
    use std::collections::HashMap;
    use std::rc::Rc;

    use crate::build::BuildRefusal;
    use crate::build::derived::{self, Derived};
    use crate::{Face, ImportRefusal, Solid};

    /// A kept verdict: the refusal, or none for a solid that passed.
    type Verdict = Option<ImportRefusal>;
    /// Solid name, whether the caller built the faces, and the face names.
    type Key = (String, bool, Vec<String>);

    struct Kept {
        faces: Vec<Face>,
        placed: Placed,
        verdict: Verdict,
    }

    /// What was placed for the faces when their pairs were proved.
    enum Placed {
        Here(Option<Rc<Derived>>),
        /// Whether anything was, in an earlier opening. The same faces are given
        /// the same places again.
        Earlier(bool),
    }

    impl Kept {
        fn answers(&self, faces: &[Face]) -> bool {
            let placed = derived::for_faces(faces);
            self.faces == faces
                && match &self.placed {
                    Placed::Here(here) => {
                        here.as_ref().map(Rc::as_ptr) == placed.as_ref().map(Rc::as_ptr)
                    }
                    Placed::Earlier(any) => *any == placed.is_some(),
                }
        }
    }

    /// A solid whose faces an opening proved not to cross.
    #[derive(Clone, Debug)]
    pub(crate) struct Proved {
        name: String,
        built: bool,
        faces: Vec<Face>,
        placed: bool,
    }

    /// The solids proved in the scope that is open.
    pub(crate) fn passed() -> Vec<Proved> {
        KEPT.with(|kept| {
            let kept = kept.borrow();
            let mut all: Vec<Proved> = kept
                .iter()
                .flatten()
                .flat_map(|((name, built, _), entries)| {
                    entries
                        .iter()
                        .filter(|entry| entry.verdict.is_none())
                        .map(|entry| Proved {
                            name: name.clone(),
                            built: *built,
                            faces: entry.faces.clone(),
                            placed: match &entry.placed {
                                Placed::Here(here) => here.is_some(),
                                Placed::Earlier(any) => *any,
                            },
                        })
                })
                .collect();
            all.sort_by(|a, b| (&a.name, a.built, a.placed).cmp(&(&b.name, b.built, b.placed)));
            all
        })
    }

    /// Why this opening could not make a solid exact, if it has tried. It has no
    /// more to spend on a second try than it had on the first.
    pub(crate) fn refused(solid: &Solid) -> Option<BuildRefusal> {
        REFUSED.with(|refused| {
            let refused = refused.borrow();
            let (_, error) = refused.iter().find(|(known, _)| known == solid)?;
            Some(error.clone().into())
        })
    }

    /// Keeps why a solid could not be made exact, until the scope ends.
    pub(crate) fn refuse(solid: &Solid, refusal: &BuildRefusal) {
        if KEPT.with(|kept| kept.borrow().is_some()) {
            let why = (*refusal.error).clone();
            REFUSED.with(|refused| refused.borrow_mut().push((solid.clone(), why)));
        }
    }

    /// Takes over what an earlier opening proved, for the scope that is open.
    pub(crate) fn trust(proved: &[Proved]) {
        KEPT.with(|kept| {
            if let Some(kept) = kept.borrow_mut().as_mut() {
                for solid in proved {
                    kept.entry(key(&solid.name, solid.built, &solid.faces))
                        .or_default()
                        .push(Kept {
                            faces: solid.faces.clone(),
                            placed: Placed::Earlier(solid.placed),
                            verdict: None,
                        });
                }
            }
        });
    }

    thread_local! {
        static KEPT: RefCell<Option<HashMap<Key, Vec<Kept>>>> = const { RefCell::new(None) };
        /// Solids that no way of building made exact, each with why.
        static REFUSED: RefCell<Vec<(Solid, ImportRefusal)>> = const { RefCell::new(Vec::new()) };
    }

    /// Keeps verdicts until the outermost scope ends.
    #[must_use]
    pub(crate) struct Scope(bool);

    impl Drop for Scope {
        fn drop(&mut self) {
            if self.0 {
                let _ = KEPT.try_with(|kept| kept.borrow_mut().take());
                let _ = REFUSED.try_with(|refused| refused.borrow_mut().clear());
            }
        }
    }

    /// The verdicts that were kept when a scope of its own began, put back when it ends.
    #[must_use]
    pub(crate) struct Aside {
        kept: Option<HashMap<Key, Vec<Kept>>>,
        refused: Vec<(Solid, ImportRefusal)>,
    }

    impl Drop for Aside {
        fn drop(&mut self) {
            let _ = KEPT.try_with(|kept| *kept.borrow_mut() = self.kept.take());
            let refused = std::mem::take(&mut self.refused);
            let _ = REFUSED.try_with(|own| *own.borrow_mut() = refused);
        }
    }

    /// A scope that knows nothing of the one it is in, and leaves nothing in it. What is
    /// worked out once for whoever asks first must not hang on what that one had proved.
    pub(crate) fn aside() -> Aside {
        Aside {
            kept: KEPT.with(|kept| kept.borrow_mut().replace(HashMap::new())),
            refused: REFUSED.with(|refused| std::mem::take(&mut *refused.borrow_mut())),
        }
    }

    pub(crate) fn scope() -> Scope {
        KEPT.with(|kept| {
            let mut kept = kept.borrow_mut();
            let outermost = kept.is_none();
            if outermost {
                *kept = Some(HashMap::new());
            }
            Scope(outermost)
        })
    }

    fn key(name: &str, built: bool, faces: &[Face]) -> Key {
        (
            name.to_owned(),
            built,
            faces.iter().map(|face| face.name.clone()).collect(),
        )
    }

    pub(super) fn find(
        name: &str,
        built: bool,
        faces: &[Face],
    ) -> Option<Result<(), BuildRefusal>> {
        KEPT.with(|kept| {
            let kept = kept.borrow();
            let entry = kept
                .as_ref()?
                .get(&key(name, built, faces))?
                .iter()
                .find(|entry| entry.answers(faces))?;
            Some(match &entry.verdict {
                None => Ok(()),
                Some(error) => Err(error.clone().into()),
            })
        })
    }

    pub(super) fn keep(
        name: &str,
        built: bool,
        faces: &[Face],
        verdict: &Result<(), BuildRefusal>,
    ) {
        let verdict = verdict
            .as_ref()
            .err()
            .map(|refusal| (*refusal.error).clone());
        KEPT.with(|kept| {
            if let Some(kept) = kept.borrow_mut().as_mut() {
                kept.entry(key(name, built, faces)).or_default().push(Kept {
                    faces: faces.to_vec(),
                    placed: Placed::Here(derived::for_faces(faces)),
                    verdict,
                });
            }
        });
    }
}

/// Decides every pair, those that run along or square to one axis by their
/// outlines first when `prisms` is given.
fn check_pairs(
    name: &str,
    faces: &[Face],
    mut prepared: Option<&mut crate::curved::Scratch>,
    mut prisms: Option<crate::prism::Prisms>,
    deadline: Option<std::time::Instant>,
    thorough: bool,
) -> Result<(), BuildRefusal> {
    // A rim-defined cone beyond the automatic cap is refused with its numbers
    // before any pair is examined.
    for face in faces {
        crate::cone::rim_cone(face).map_err(BuildRefusal::from)?;
    }
    // A face with rebuilt vertices or edges is checked on its built geometry:
    // its written polygon is off by up to 1 nm, and its box is grown by that.
    let derived = crate::build::derived::for_faces(faces);
    let rebuilt = |face: &Face| {
        derived
            .as_ref()
            .is_some_and(|derived| derived.faces.contains(&face.name))
    };
    let polys: Vec<Option<Poly>> = faces
        .iter()
        .map(|face| {
            if rebuilt(face) {
                return Ok(None);
            }
            poly(face).map_err(BuildRefusal::from)
        })
        .collect::<Result<_, _>>()?;
    let mut dec = catallax_numbers::Decider::default();
    dec.set_deadline(deadline);
    let near = Near::new(
        polys
            .iter()
            .map(|poly| {
                holding(
                    poly.iter()
                        .flat_map(|p| &p.segments)
                        .flat_map(|s| [&s.0, &s.1]),
                )
            })
            .collect(),
    );
    for i in 0..polys.len() {
        dec.check_deadline_if_set()
            .map_err(|_| ImportRefusal::ResourceLimit)?;
        let Some(a) = &polys[i] else { continue };
        for j in near.after(i) {
            if let Some(b) = &polys[j]
                && faces_intersect(a, b)
            {
                return Err(ImportRefusal::SelfIntersecting {
                    solid: name.into(),
                    faces: [a.name.to_string(), b.name.to_string()],
                }
                .into());
            }
        }
    }
    let bounds: Vec<_> = faces
        .iter()
        .map(|face| {
            // The numerical admission proves pairs one at a time, as many as a
            // fixed allowance reaches. A tighter box would change which.
            let bounds = if faces.len() > 2 {
                crate::curved::edge_bounds(face)
            } else {
                crate::curved::face_bounds(face)
            };
            if rebuilt(face) {
                bounds.map(crate::build::derived::widen)
            } else {
                bounds
            }
        })
        .collect();
    let mut own = None;
    let mut unverified: Option<(usize, usize, crate::curved::NotVerified)> = None;
    // Only pairs with a face that is not a planar polygon are left.
    let near = Near::new(
        bounds
            .iter()
            .map(|bounds| bounds.as_ref().and_then(holding))
            .collect(),
    );
    'pairs: for i in 0..polys.len() {
        for j in near.after(i) {
            if !thorough && unverified.is_some() {
                break 'pairs;
            }
            if polys[i].is_some() && polys[j].is_some() {
                continue;
            }
            if let (Some(a), Some(b)) = (&bounds[i], &bounds[j])
                && crate::curved::apart(a, b)
            {
                continue;
            }
            if crate::curved::bands_apart(&faces[i], &faces[j]) {
                continue;
            }
            match crate::hull::apart(&faces[i], &faces[j], &mut dec) {
                Ok(true) => continue,
                Ok(false) => {}
                Err(refusal) => {
                    unverified.get_or_insert((i, j, refusal));
                    continue;
                }
            }
            let ready = match prepared.as_deref_mut() {
                Some(scratch) => Ok(scratch),
                None => own
                    .get_or_insert_with(|| crate::curved::scratch(faces, deadline))
                    .as_mut()
                    .map_err(|failure| &*failure),
            };
            let outcome = match ready {
                Ok(s) => {
                    let (fa, fb) = (s.faces[i], s.faces[j]);
                    let outlined = match &mut prisms {
                        Some(prisms) => prisms.apart(&s.model, faces, &s.faces, [i, j], &mut dec),
                        None => Ok(false),
                    };
                    outlined
                        .and_then(|apart| {
                            Ok(apart
                                || crate::hull::apart_on_trimmed_carriers(
                                    &faces[i],
                                    &faces[j],
                                    &s.model,
                                    [fa, fb],
                                    &mut dec,
                                )?)
                        })
                        .and_then(|apart| {
                            if apart {
                                Ok(false)
                            } else {
                                crate::curved::pair_intersects_checked(
                                    &mut s.model,
                                    fa,
                                    fb,
                                    &mut dec,
                                )
                            }
                        })
                }
                Err(failure) => {
                    unverified.get_or_insert_with(|| {
                        let reason = catallax_numbers::Refusal::new(
                            "import.pair-setup",
                            format!(
                                "the faces could not be set up for the intersection engine: {:?}",
                                failure.error
                            ),
                        );
                        (i, j, reason)
                    });
                    continue;
                }
            };
            match outcome {
                Ok(true) => {
                    return Err(ImportRefusal::SelfIntersecting {
                        solid: name.into(),
                        faces: [faces[i].name.clone(), faces[j].name.clone()],
                    }
                    .into());
                }
                Ok(false) => {}
                Err(reason) => {
                    unverified.get_or_insert((i, j, reason));
                }
            }
        }
    }
    match unverified {
        None => Ok(()),
        Some((i, j, refusal)) => Err(ImportRefusal::SelfIntersectionNotVerified {
            solid: name.into(),
            faces: [faces[i].name.clone(), faces[j].name.clone()],
            reason: refusal.to_string(),
            refusal: Some(Box::new(refusal)),
        }
        .into()),
    }
}

/// Refuses a file when two faces of one solid intersect, and when a pair of faces
/// cannot be decided. Separate solids are not compared.
pub fn check_self_intersection(file: &StepFile) -> Result<(), ImportRefusal> {
    file.solids.iter().try_for_each(check_solid)
}

#[cfg(test)]
mod verdict_tests {
    use super::*;
    use crate::fixtures;
    use catallax_numbers::{current_operation_work, with_operation_budget};

    thread_local! {
        /// Planar face pairs this thread has proved.
        pub(super) static PAIRS: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
    }

    /// A capped cylinder: its wall meets each cap along a circle, so both
    /// pairs go to the exact engine.
    fn cylinder() -> Solid {
        let mut source = fixtures::Soup::new();
        source.cylinder(["0", "0", "0"], 2, "2", "1", fixtures::Caps::Both);
        let mut file = crate::read_step(source.finish().as_bytes()).unwrap();
        file.solids.remove(0)
    }

    #[test]
    fn one_opening_proves_a_face_list_once() {
        let solid = cylinder();
        let check = || {
            let before = current_operation_work().used;
            let verdict = check_faces(&solid.name, &solid.faces, None);
            (
                format!("{verdict:?}"),
                current_operation_work().used - before,
            )
        };
        let ((alone, again), work) = with_operation_budget(20_000_000, || (check(), check()));
        assert!(!work.exhausted);
        assert!(alone.1 > 0);
        // Outside an opening each check proves its pairs again.
        assert_eq!(again, alone);
        let ((first, reused), work) = with_operation_budget(20_000_000, || {
            let _verdicts = verdict_scope();
            (check(), check())
        });
        assert!(!work.exhausted);
        assert_eq!(first, alone);
        // The same faces in the same opening get the same verdict, unpaid.
        assert_eq!(reused, (alone.0.clone(), 0));
        // A changed face list is proved afresh.
        let mut moved = solid.clone();
        moved.faces.swap(0, 1);
        let (fresh, _) = with_operation_budget(20_000_000, || {
            let _verdicts = verdict_scope();
            check();
            let before = current_operation_work().used;
            check_faces(&moved.name, &moved.faces, None).ok();
            current_operation_work().used - before
        });
        assert!(fresh > 0);
    }

    #[test]
    fn faces_apart_are_not_proved_against_each_other() {
        // Separate unit boxes in one face list. A face meets the four beside it
        // and no other, so each box is twelve proofs however many there are.
        // Proving every pair of 32 boxes would take 18,336.
        let proofs = |boxes: usize| {
            let mut source = fixtures::Soup::new();
            for k in 0..boxes {
                let (low, high) = ((3 * k).to_string(), (3 * k + 1).to_string());
                source.box_with_holes([&low, "0", "0"], [&high, "1", "1"], &Default::default());
            }
            let mut file = crate::read_step(source.finish().as_bytes()).unwrap();
            let solid = file.solids.remove(0);
            PAIRS.set(0);
            check_faces(&solid.name, &solid.faces, None).unwrap();
            PAIRS.get()
        };
        assert_eq!((proofs(4), proofs(32)), (48, 384));
    }

    #[test]
    fn a_face_pair_is_proved_again() {
        // The numerical admission checks face pairs once per opening. Two of
        // these three pairs meet along a circle and reach the exact engine.
        let solid = cylinder();
        let mut paid = 0;
        for (i, j) in [(0, 1), (0, 2), (1, 2)] {
            let pair = [solid.faces[i].clone(), solid.faces[j].clone()];
            let check = || {
                let before = current_operation_work().used;
                let verdict = check_faces(&solid.name, &pair, None);
                (
                    format!("{verdict:?}"),
                    current_operation_work().used - before,
                )
            };
            let ((first, again), work) = with_operation_budget(20_000_000, || {
                let _verdicts = verdict_scope();
                (check(), check())
            });
            assert!(!work.exhausted);
            assert_eq!(again, first, "pair {i} and {j}");
            paid += first.1;
        }
        assert!(paid > 0);
    }
}
