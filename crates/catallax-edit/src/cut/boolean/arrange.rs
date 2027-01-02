//! Cuts any number of faces along each other at once.
//!
//! A Boolean cuts the faces of one closed body by those of another. The moved
//! faces of a wall are no body yet: they run past the corners where they will
//! end, and any of them may meet any other. So every pair is asked for its
//! shared curve, every curve is cut where a third face goes through it, and
//! each face is cut along all its curves together. Which parts stay is asked of
//! the caller, one point of a part at a time. A curve with a free end parts
//! nothing. A part that should not have stayed, or one that is missing, leaves
//! edges without a second face, and that is refused.

use std::ops::ControlFlow;

use crate::close::{CONTACT, CUT_BESIDE, FIT_STRAY, JOIN, LINE_ACROSS};
use catallax_numbers::scoped_offered;

use super::*;
use crate::geom::{Part, add};
use crate::meet::section::{Shared, sections_in};

/// What is known of two faces that go on into each other and also cross.
pub(crate) struct Known {
    /// The edges and the corners at which they go on into each other.
    pub edges: Vec<usize>,
    pub corners: Vec<V>,
    /// The parts of each in which it may come to the other elsewhere, where
    /// they were searched.
    pub open: Option<[Vec<Part>; 2]>,
}

impl Known {
    /// Whether a point is where the two go on into each other.
    pub fn joins(&self, read: &Read<'_>, p: V) -> bool {
        self.corners.iter().any(|q| dist(*q, p) <= CUT_BESIDE)
            || self.edges.iter().any(|edge| {
                let chords = &read.chords[*edge];
                chords.bounds.grown(CUT_BESIDE).holds(p)
                    && read.nearest_on(*edge, p).gap <= CUT_BESIDE
            })
    }

    /// Whether a curve the two share inside a box is no more than that.
    pub fn runs(&self, read: &Read<'_>, curve: &Curve, range: [f64; 2], bounds: &Bounds) -> bool {
        let points = (0..=64).map(|k| {
            let t = range[0] + (range[1] - range[0]) * f64::from(k) / 64.0;
            curve.point(t)
        });
        let mut points = points.filter(|p| bounds.holds(*p));
        points.all(|p| self.joins(read, p))
    }
}

/// The corners and cuts found so far.
struct Net<'a> {
    read: Read<'a>,
    paving: Paving,
    /// Points on each edge: the parameter and the vertex.
    paves: Vec<Vec<(f64, usize)>>,
    /// Faces whose surface each edge lies in, and the stretch that does.
    lies: Vec<Vec<Lie>>,
    /// The vertices made or widened since this list was last emptied.
    touched: Vec<usize>,
}

/// Two faces that may share a curve.
struct Pair<'a> {
    faces: [usize; 2],
    surfaces: [&'a Surface; 2],
    /// Where their boxes overlap.
    common: Bounds,
    joins: Option<&'a Known>,
    /// Whether they are in one surface.
    one: bool,
    /// How deep one goes into the other before they share a curve.
    least: f64,
    /// The corners on both before any pair was searched.
    known: Vec<V>,
}

impl Pair<'_> {
    /// Whether a vertex is near enough to both to be asked whether it is on them.
    fn near(&self, v: &Vertex) -> bool {
        self.common.grown(JOIN + v.tol).holds(v.p)
    }
    fn bounds(&self) -> Bounds {
        self.common.grown(1e-3 + 1e-3 * self.common.size())
    }
    /// The curves the two surfaces share, through the corners `known`.
    fn search(&self, known: &[V], dec: &mut Decider) -> Result<Shared, Refusal> {
        let [s, t] = self.surfaces;
        let open = self.joins.and_then(|known| known.open.as_ref());
        sections_in(s, t, &self.bounds(), known, self.least, open, dec)
    }
}

impl Net<'_> {
    /// The corners that are on both surfaces of a pair.
    fn corners_on(&self, pair: &Pair<'_>) -> Vec<V> {
        let both = |v: &Vertex| {
            pair.near(v)
                && pair
                    .surfaces
                    .iter()
                    .all(|s| s.foot(v.p, None).signed.abs() <= 2.0 * JOIN + v.tol)
        };
        let joined = |p: V| pair.joins.is_some_and(|known| known.joins(&self.read, p));
        self.paving
            .vertices
            .iter()
            .filter(|v| both(v) && !joined(v.p))
            .map(|v| v.p)
            .collect()
    }

    /// Takes the curves a pair shares: its corners, and its curves into `all`.
    /// `found` is what was searched for from the corners known before any pair,
    /// and the pair is searched again where a contact has changed them since.
    fn meet(
        &mut self,
        pair: &Pair<'_>,
        found: &mut dyn FnMut(&mut Decider) -> Option<Result<Shared, Refusal>>,
        all: &mut Vec<Shares>,
        dec: &mut Decider,
    ) -> Result<(), Refusal> {
        dec.charge_work(10)?;
        if pair.one {
            return Ok(());
        }
        let touched = self
            .touched
            .iter()
            .any(|v| pair.near(&self.paving.vertices[*v]));
        let now = touched
            .then(|| self.corners_on(pair))
            .filter(|now| *now != pair.known);
        let mut shared = match now {
            Some(known) => pair.search(&known, dec)?,
            None => found(dec).expect("a pair of two surfaces is searched")?,
        };
        let [a, b] = pair.faces;
        if let Some(known) = pair.joins {
            let bounds = pair.bounds();
            let along = |own: &Section| known.runs(&self.read, &own.curve, own.range, &bounds);
            shared.curves.retain(|own| !along(own));
            shared.corners.retain(|p| !known.joins(&self.read, *p));
        }
        for p in shared.corners {
            if [a, b].iter().all(|f| self.within(*f, p, JOIN)) {
                self.contact_at(p, pair.surfaces);
            }
        }
        for section in shared.curves {
            let edge = Edge {
                curve: Arc::new(section.curve),
                range: section.range,
                ends: [0, 0],
                tol: 0.0,
            };
            let chords = Chords::of(&edge, self.read.chords.first().map_or(1e-3, |c| c.sag));
            all.push(Shares {
                faces: [a, b],
                edge,
                chords,
                closed: section.closed,
            });
        }
        Ok(())
    }

    /// The vertex at a point: one already there, or a new one. Either way it
    /// is one that a pair may have to be searched again for.
    fn vertex_at(&mut self, p: V, tol: f64) -> usize {
        let v = self.paving.vertex_at(p, tol);
        self.touched.push(v);
        v
    }

    /// The corner of a contact of two surfaces that have one normal at a point.
    /// They keep within a touch of each other round it, so a corner that is
    /// there already may be a little beside the point and is the same one.
    fn contact_at(&mut self, p: V, surfaces: [&Surface; 2]) -> usize {
        let widest = widest_corner(self.read.bounds.size());
        let same = |v: &Vertex| {
            (0..=4).all(|k| {
                let q = along(p, sub(v.p, p), f64::from(k) / 4.0);
                let feet = surfaces.map(|s| s.foot(q, None));
                feet.iter().all(|foot| foot.signed.abs() <= CONTACT)
                    && norm(cross(feet[0].normal, feet[1].normal)) <= 0.1
            })
        };
        let near = self
            .paving
            .vertices
            .iter()
            .enumerate()
            .map(|(i, v)| (dist(v.p, p), i))
            .filter(|(gap, i)| *gap <= widest && same(&self.paving.vertices[*i]))
            .min_by(|a, b| a.0.total_cmp(&b.0));
        match near {
            Some((gap, v)) => {
                self.paving.widen(v, gap);
                self.touched.push(v);
                v
            }
            None => self.vertex_at(p, 0.0),
        }
    }

    fn pave(&mut self, edge: usize, t: f64, v: usize) {
        let e = &self.read.solid.edges()[edge];
        self.paving
            .pave(&mut self.paves[edge], t, v, || e.curve.point(t));
    }

    fn within(&self, face: usize, p: V, tol: f64) -> bool {
        self.read.boxes[face].grown(tol).holds(p) && self.read.beside(face, p, tol) != Place::Out
    }
}

/// A curve two faces share.
struct Shares {
    faces: [usize; 2],
    edge: Edge,
    chords: Chords,
    closed: bool,
}

/// How far from the curve of two faces a corner on it may be.
fn aside_at(solid: &Solid, faces: [usize; 2], curve: &Curve, p: V) -> f64 {
    let surfaces = faces.map(|f| Arc::clone(&solid.faces()[f].surface));
    aside(curve, &surfaces, p)
}

/// What becomes of a part of a face.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Stay {
    Gone,
    /// It is a face of the solid.
    Kept,
    /// It is one with its other side out.
    Turned,
    /// It is one too, and nothing is left on its other side.
    Mouth,
    /// It is a face of what is left round the solid.
    Rim,
}

/// Tells what becomes of a part of a face from points inside it.
pub(crate) type Sort<'a> = dyn FnMut(usize, &[V], &mut Decider) -> Result<Stay, Refusal> + 'a;

/// The solid that faces close, and what is left round it.
pub(crate) struct Arranged {
    pub solid: Solid,
    /// The face each face of the solid is a part of.
    pub sources: Vec<usize>,
    /// The outer faces, the rims and the solid's faces from their other side,
    /// but for its mouths.
    pub round: Solid,
}

/// The corners on a curve, with the curve and the count of vertices made or
/// widened when they were read.
type OnCurve = ((usize, usize), Vec<(f64, usize)>);

/// Items too few to be worth starting threads for.
const FEW: usize = 32;

/// Works `count` items out on every core and takes them in order. `take` is handed
/// a way to have each item's value, which charges what working it out here would.
fn each<T: Send>(
    count: usize,
    work: impl Fn(usize, &mut Decider) -> T + Sync,
    dec: &mut Decider,
    mut take: impl FnMut(usize, &mut dyn FnMut(&mut Decider) -> T, &mut Decider) -> Result<(), Refusal>,
) -> Result<(), Refusal> {
    if count < FEW {
        for i in 0..count {
            take(i, &mut |dec| work(i, dec), dec)?;
        }
        return Ok(());
    }
    let ended = scoped_offered(count, work, dec, |i, value, dec| {
        match take(i, value, dec) {
            Ok(()) => ControlFlow::Continue(()),
            Err(refusal) => ControlFlow::Break(refusal),
        }
    });
    match ended {
        ControlFlow::Continue(()) => Ok(()),
        ControlFlow::Break(refusal) => Err(refusal),
    }
}

/// Cuts faces along each other and joins the parts that `keep` keeps into a
/// closed solid. `apart` tells pairs that are proved not to cross, `beside` what
/// is known of pairs that go on into each other and cross elsewhere, and `laid`
/// the edges that lie in a face beside those of its own. `keep` is
/// given
/// a face and points inside one part of it, those with the most room first.
/// `None` where no part is kept.
///
/// Each part that is `Rim` and the `outer` faces, which nothing here cuts, make
/// a second solid with the kept parts turned over: what is left of a body that
/// the first is taken out of.
pub(crate) fn arrange(
    sheets: &Solid,
    apart: &dyn Fn(usize, usize) -> bool,
    beside: &BTreeMap<(usize, usize), Known>,
    laid: &[(usize, usize)],
    outer: &[Face],
    keep: &mut Sort<'_>,
    dec: &mut Decider,
) -> Result<Option<Arranged>, Refusal> {
    let count = sheets.faces().len();
    let known_of = |a: usize, b: usize| beside.get(&(a.min(b), a.max(b)));
    // How deep one sheet goes into another before it goes through it: the same
    // as where two bodies are cut, each sheet being as far off as any.
    let least = known_to(sheets, sheets);
    let mut net = Net {
        read: Read::new(sheets, dec)?,
        paving: Paving::of(sheets.vertices().to_vec()),
        paves: sheets
            .edges()
            .iter()
            .map(|e| vec![(e.range[0], e.ends[0]), (e.range[1], e.ends[1])])
            .collect(),
        lies: vec![Vec::new(); sheets.edges().len()],
        touched: Vec::new(),
    };
    // Edges that lie in one face cross each other there.
    for (i, &(a, face)) in laid.iter().enumerate() {
        for &(b, _) in laid[i + 1..].iter().filter(|(b, f)| *f == face && *b != a) {
            dec.charge_work(4)?;
            let edges = [a, b].map(|e| &sheets.edges()[e]);
            let chords = [a, b].map(|e| net.read.chords[e].clone());
            let reach = JOIN + edges[0].tol + edges[1].tol;
            let slack = reach + 2.0 * (chords[0].sag + chords[1].sag);
            for i in 0..chords[0].p.len() - 1 {
                for j in 0..chords[1].p.len() - 1 {
                    let pair = [(&chords[0], i), (&chords[1], j)];
                    let [p, q] = pair.map(|(c, k)| [c.p[k], c.p[k + 1]]);
                    let (gap, s, t) = chord_gap(p, q);
                    if gap > slack {
                        continue;
                    }
                    let [(c, i), (d, j)] = pair;
                    let start = [
                        c.t[i] + s * (c.t[i + 1] - c.t[i]),
                        d.t[j] + t * (d.t[j + 1] - d.t[j]),
                    ];
                    if let Some([s, t]) = meet(edges[0], edges[1], start, reach) {
                        let v = net.vertex_at(edges[0].curve.point(s), reach);
                        net.pave(a, s, v);
                        net.pave(b, t, v);
                    }
                }
            }
        }
    }
    // Where an edge goes through another face, or lies in it: how steeply, the
    // edge, the face and the place on the edge.
    let mut found: Vec<(f64, usize, usize, f64)> = Vec::new();
    // The faces that each edge lies in beside those that it bounds.
    let mut held: Vec<Vec<usize>> = vec![Vec::new(); sheets.edges().len()];
    for &(edge, face) in laid {
        held[edge].push(face);
    }
    for edge in 0..sheets.edges().len() {
        let e = &sheets.edges()[edge];
        let reach = JOIN + e.tol;
        let users: Vec<usize> = net.read.users[edge].iter().map(|u| u.0).collect();
        if users.is_empty() && held[edge].is_empty() {
            continue;
        }
        let bounds = net.read.chords[edge].bounds.grown(reach);
        for face in 0..count {
            // An edge of a face that is apart from this one does not come to it. But a
            // face that the edge only lies in may be a sheet that this one crosses, and
            // their curve goes on through the edge.
            if users.contains(&face)
                || users.iter().any(|own| apart(*own, face))
                    && held[edge].iter().all(|own| apart(*own, face))
                || !bounds.meets(&net.read.boxes[face])
            {
                continue;
            }
            dec.charge_work(1)?;
            let surface = &sheets.faces()[face].surface;
            // Where the face goes on from a face of the edge, the edge leaves
            // it at their common edge.
            let joins: Vec<&Known> = users
                .iter()
                .filter_map(|own| known_of(*own, face))
                .collect();
            let deep = least.max(2.0 * (reach - JOIN));
            let hits = roots::crossings_known_to(&e.curve, e.range, surface, reach, deep, dec)?;
            for hit in hits {
                let leaves = |t: &f64| {
                    let p = e.curve.point(*t);
                    joins.iter().any(|known| known.joins(&net.read, p))
                };
                if hit.over.iter().any(leaves) {
                    continue;
                }
                // As where two bodies are cut: that an edge no longer than the
                // reach is covered says nothing.
                let small = e.ends[0] != e.ends[1] && short(&e.curve, e.range, reach);
                if hit.covers(e.range) && !small || lying(&e.curve, hit.over, surface, reach) {
                    net.lies[edge].push((face, hit.over));
                    found.extend(hit.over.map(|t| (f64::INFINITY, edge, face, t)));
                    continue;
                }
                let normal = surface.foot(e.curve.point(hit.t), None).normal;
                let steep = e.curve.tangent(hit.t);
                let steep = steep.map_or(0.0, |way| dot(way, normal).abs());
                found.push((steep, edge, face, hit.t));
            }
        }
    }
    // The clearest first. An edge that grazes a face keeps near it over a
    // stretch, and a corner in the stretch is the whole contact.
    found.sort_by(|a, b| b.0.total_cmp(&a.0));
    for (steep, edge, face, t) in found {
        let e = &sheets.edges()[edge];
        let reach = JOIN + e.tol;
        let p = e.curve.point(t);
        if !net.within(face, p, reach) {
            continue;
        }
        let surface = &sheets.faces()[face].surface;
        if steep.is_finite()
            && grazes(
                &e.curve,
                t,
                &net.paves[edge],
                surface,
                reach.max(CONTACT),
                dec,
            )?
        {
            continue;
        }
        let v = net.vertex_at(p, e.tol);
        net.pave(edge, t, v);
        if let Place::On(crossed) = net.read.beside(face, p, reach) {
            let near = net.read.nearest_on(crossed, p);
            net.pave(crossed, near.t, v);
        }
    }
    // The curves that pairs of faces share. The pairs are searched on every core,
    // from the corners known now, and taken in order.
    let mut pairs = Vec::new();
    for a in 0..count {
        for b in a + 1..count {
            if apart(a, b) || !net.read.boxes[a].grown(JOIN).meets(&net.read.boxes[b]) {
                continue;
            }
            // What is read of a pair here is not charged, and a stop is asked for.
            dec.charge_traversal(0)?;
            let common = net.read.boxes[a].overlap(&net.read.boxes[b]);
            let (s, t) = (&*sheets.faces()[a].surface, &*sheets.faces()[b].surface);
            // Two faces in one surface share no curve. Their boundaries, which
            // other faces cut, are what parts them.
            let one = Arc::ptr_eq(&sheets.faces()[a].surface, &sheets.faces()[b].surface)
                || s.same_over(t, &common.grown(JOIN), CONTACT) == Some(true);
            let mut pair = Pair {
                faces: [a, b],
                surfaces: [s, t],
                common,
                joins: known_of(a, b),
                one,
                least,
                known: Vec::new(),
            };
            if !one {
                pair.known = net.corners_on(&pair);
            }
            pairs.push(pair);
        }
    }
    net.touched.clear();
    let mut all: Vec<Shares> = Vec::new();
    let search = |i: usize, dec: &mut Decider| {
        let pair: &Pair<'_> = &pairs[i];
        (!pair.one).then(|| pair.search(&pair.known, dec))
    };
    each(pairs.len(), search, dec, |i, found, dec| {
        net.meet(&pairs[i], found, &mut all, dec)
    })?;
    // Where a third face goes through a shared curve, three curves meet.
    let mut through = Vec::new();
    for (k, shares) in all.iter().enumerate() {
        let [a, b] = shares.faces;
        for face in (0..count).filter(|f| *f != a && *f != b) {
            if shares
                .chords
                .bounds
                .grown(CONTACT)
                .meets(&net.read.boxes[face])
                && !apart(a, face)
                && !apart(b, face)
            {
                through.push((k, face));
            }
        }
    }
    let search = |i: usize, dec: &mut Decider| {
        let (k, face): (usize, usize) = through[i];
        let e = &all[k].edge;
        roots::crossings_known_to(
            &e.curve,
            e.range,
            &sheets.faces()[face].surface,
            CONTACT,
            least,
            dec,
        )
    };
    let mut on: Option<OnCurve> = None;
    each(through.len(), search, dec, |i, found, dec| {
        let (k, face) = through[i];
        let shares = &all[k];
        let [a, b] = shares.faces;
        let e = &shares.edge;
        dec.charge_work(1)?;
        let surface = Arc::clone(&sheets.faces()[face].surface);
        for hit in found(dec)? {
            let ends = if lying(&e.curve, hit.over, &surface, CONTACT) {
                hit.over.to_vec()
            } else {
                vec![hit.t]
            };
            for t in ends {
                // The curve and the surface go on far past the faces, and
                // most of their meetings are nobody's corner.
                let p = e.curve.point(t);
                let near = |f: &usize| net.read.boxes[*f].grown(0.1).holds(p);
                if ![a, b, face].iter().all(near) {
                    continue;
                }
                if hit.t.total_cmp(&t).is_eq() {
                    // The corners on the curve are read from every vertex,
                    // and stay until a vertex is made or widened.
                    let as_now = (k, net.touched.len());
                    if on.as_ref().is_none_or(|(at, _)| *at != as_now) {
                        on = Some((as_now, on_curve(&net, shares)));
                    }
                    let known = &on.as_ref().expect("just read").1;
                    // A touch is found only as near as a touch is wide, so a
                    // corner within that of it is its corner. Where the
                    // curve goes through the face, a corner stands for the
                    // place only as far as the curve keeps within what the
                    // sheets are known to: deeper, it has gone through the
                    // face before and this is a corner more.
                    let within = if hit.through { least } else { CONTACT };
                    if grazes(&e.curve, t, known, &surface, within, dec)? {
                        continue;
                    }
                }
                let off = aside_at(sheets, [a, b], &e.curve, p)
                    .max(aside_at(sheets, [a, face], &e.curve, p))
                    .max(aside_at(sheets, [b, face], &e.curve, p));
                if [a, b, face]
                    .iter()
                    .all(|f| net.within(*f, p, CONTACT + off))
                {
                    net.vertex_at(p, off);
                }
            }
        }
        Ok(())
    })?;
    // Every corner is known. The edges are cut, then the shared curves.
    let mut pieces: Vec<Piece> = Vec::new();
    let mut parts: Vec<Vec<usize>> = Vec::new();
    for (e, paves) in sheets.edges().iter().zip(&mut net.paves) {
        paves.sort_by(|a, b| a.0.total_cmp(&b.0));
        let mut own = Vec::new();
        for pair in paves.windows(2) {
            let ([a, b], ends) = ([pair[0].0, pair[1].0], [pair[0].1, pair[1].1]);
            if ends[0] == ends[1] && paves.len() > 2 && e.curve.length([a, b]) <= 8.0 * JOIN {
                continue;
            }
            own.push(pieces.len());
            pieces.push(Piece {
                curve: Arc::clone(&e.curve),
                range: [a, b],
                ends,
                tol: e.tol,
            });
        }
        parts.push(own);
    }
    let of_edges = pieces.len();
    let mut inner: Vec<BTreeSet<usize>> = vec![BTreeSet::new(); count];
    for &(edge, face) in laid {
        inner[face].extend(&parts[edge]);
    }
    for (edge, lies) in net.lies.iter().enumerate() {
        for &(face, [from, to]) in lies {
            for &piece in &parts[edge] {
                let [a, b] = pieces[piece].range;
                if (from..=to).contains(&(0.5 * (a + b)))
                    && net
                        .read
                        .beside(face, pieces[piece].middle(), JOIN + pieces[piece].tol)
                        == Place::In
                {
                    inner[face].insert(piece);
                }
            }
        }
    }
    for shares in &all {
        dec.charge_work(4)?;
        cut_curve(&mut net, shares, &parts, &mut pieces, &mut inner)?;
    }
    // Cut the faces, and ask of each part whether it stays.
    let mut out = Solid::of(
        net.paving.vertices.clone(),
        pieces
            .iter()
            .map(|p| Edge {
                curve: Arc::clone(&p.curve),
                range: p.range,
                ends: p.ends,
                tol: p.tol,
            })
            .collect(),
        Vec::new(),
    );
    // The faces of the solid, and what is left round it beside the outer faces.
    let (mut sources, mut rims) = (Vec::new(), Vec::new());
    // The parts of each face. A face that fails is refused at its turn below.
    let mut cut_faces = Vec::with_capacity(inner.len());
    for (face, cuts) in inner.iter().enumerate() {
        dec.charge_traversal(0)?;
        let f = &sheets.faces()[face];
        let rows: Vec<Vec<Dart>> = f
            .loops
            .iter()
            .map(|row| darts(row, &parts))
            .filter(|row| !row.is_empty())
            .collect();
        // A piece of the face's own boundary cuts nothing.
        let own: BTreeSet<usize> = rows.iter().flatten().map(|d| d.piece).collect();
        let cuts = once(&pieces, &own, cuts);
        let found = regions(
            &net.read,
            0,
            face,
            &rows,
            &cuts,
            &pieces,
            of_edges,
            &net.paving.vertices,
            &f.points,
            true,
        );
        cut_faces.push((cuts, found));
    }
    // Points inside each part that was cut are found on every core: this takes
    // most of the stage. It charges nothing, and each part asks for a stop.
    let charted: Vec<&Region> = cut_faces
        .iter()
        .flat_map(|(_, found)| found.iter().flatten())
        .filter(|region| region.chart.is_some())
        .collect();
    let mut found_inside = Vec::with_capacity(charted.len());
    let search = |i: usize, dec: &mut Decider| {
        dec.charge_traversal(0)?;
        Ok::<_, Refusal>(chart_points(charted[i]))
    };
    each(charted.len(), search, dec, |_, found, dec| {
        found_inside.push(found(dec)?);
        Ok(())
    })?;
    let mut found_inside = found_inside.into_iter();
    for (face, (cuts, found)) in cut_faces.into_iter().enumerate() {
        let f = &sheets.faces()[face];
        dec.charge_work(1 + 4 * cuts.len() as u64)?;
        let found = found?;
        let mut own: Vec<(Stay, Face)> = Vec::new();
        for region in found {
            let inside = if region.chart.is_some() {
                found_inside.next().expect("a part of each was found")
            } else {
                points_in(&net.read, &region)
            };
            if inside.is_empty() {
                return Err(refuse(
                    "tolerant.side",
                    "a part of a moved face is too thin to place",
                ));
            }
            let stays = keep(face, &inside, dec)?;
            if stays == Stay::Gone {
                continue;
            }
            let part = Face {
                loops: region
                    .loops
                    .iter()
                    .flat_map(|row| simple_loops(row, &pieces))
                    .map(|row| {
                        row.iter()
                            .map(|d| Use {
                                edge: d.piece,
                                forward: d.forward,
                            })
                            .collect()
                    })
                    .collect(),
                points: region.points.clone(),
                ..f.clone()
            };
            own.push((stays, part));
        }
        for (stays, part) in healed(own, &cuts) {
            if stays == Stay::Rim {
                rims.push(part);
                continue;
            }
            sources.push(face);
            if stays == Stay::Turned {
                let mut part = part;
                part.turn_over();
                out.faces_mut().push(part);
                continue;
            }
            if stays == Stay::Kept {
                let mut other = part.clone();
                other.turn_over();
                rims.push(other);
            }
            out.faces_mut().push(part);
        }
    }
    if out.faces().is_empty() {
        return Ok(None);
    }
    weld(out.faces_mut(), &pieces);
    if let Some(piece) = open_edge(&out) {
        return Err(open_at(pieces[piece].middle()));
    }
    let mut round = Solid::of(out.vertices().to_vec(), out.edges().to_vec(), Vec::new());
    if !outer.is_empty() {
        round.faces_mut().extend(outer.iter().map(|face| {
            Face {
                loops: face
                    .loops
                    .iter()
                    .map(|row| {
                        let of = |d: Dart| Use {
                            edge: d.piece,
                            forward: d.forward,
                        };
                        darts(row, &parts).into_iter().map(of).collect()
                    })
                    .collect(),
                ..face.clone()
            }
        }));
        round.faces_mut().extend(rims);
        weld(round.faces_mut(), &pieces);
        if let Some(piece) = open_edge(&round) {
            return Err(open_at(pieces[piece].middle()));
        }
        finish(&mut round, &[sheets], dec)?;
    }
    finish(&mut out, &[sheets], dec)?;
    Ok(Some(Arranged {
        solid: out,
        sources,
        round,
    }))
}

fn open_at(p: V) -> Refusal {
    refuse(
        "tolerant.section",
        format!(
            "the moved faces do not close near ({:.3}, {:.3}, {:.3})",
            p[0], p[1], p[2]
        ),
    )
}

/// The pieces that cut a face, without its `own` boundary's and with one of
/// each that lie in one place: two there have no order round their ends.
fn once(pieces: &[Piece], own: &BTreeSet<usize>, cuts: &BTreeSet<usize>) -> Vec<usize> {
    let between = |i: usize| {
        let [a, b] = pieces[i].ends;
        [a.min(b), a.max(b)]
    };
    let mut there: BTreeMap<[usize; 2], Vec<usize>> = BTreeMap::new();
    for &i in own {
        there.entry(between(i)).or_default().push(i);
    }
    let mut out = Vec::new();
    for &i in cuts.difference(own) {
        let beside = there.entry(between(i)).or_default();
        if beside
            .iter()
            .all(|j| runs_with(&pieces[i], &pieces[*j], 0.0).is_none())
        {
            beside.push(i);
            out.push(i);
        }
    }
    out
}

/// Joins the parts of a face that have the same fate across the cuts between
/// them. A sheet cuts a face as far as it goes, and where nothing of the sheet
/// stays the cut parts nothing. Left there, it may run into the face's own
/// boundary as closely as no reader can tell apart.
fn healed(mut parts: Vec<(Stay, Face)>, cuts: &[usize]) -> Vec<(Stay, Face)> {
    for cut in cuts {
        let place = |forward: bool| {
            parts.iter().enumerate().find_map(|(i, (_, part))| {
                part.loops.iter().enumerate().find_map(|(r, row)| {
                    let on = |u: &Use| u.edge == *cut && u.forward == forward;
                    Some((i, r, row.iter().position(on)?))
                })
            })
        };
        let (Some((i, r, a)), Some((j, q, b))) = (place(true), place(false)) else {
            continue;
        };
        if parts[i].0 != parts[j].0 {
            continue;
        }
        if i == j {
            without(&mut parts[i].1.loops, (r, a), (q, b));
            continue;
        }
        let count = parts[i].1.loops.len();
        let other = parts[j].1.clone();
        let whole = &mut parts[i].1;
        whole.loops.extend(other.loops);
        whole.points.extend(other.points);
        without(&mut whole.loops, (r, a), (count + q, b));
        parts.swap_remove(j);
    }
    parts
}

/// Takes an edge out of boundaries that go along it both ways. Two boundaries
/// become one, and one becomes two.
fn without(loops: &mut Vec<Vec<Use>>, (r, a): (usize, usize), (q, b): (usize, usize)) {
    let after = |row: &[Use], k: usize| [&row[k + 1..], &row[..k]].concat();
    if r == q {
        let row = loops.swap_remove(r);
        let (low, high) = (a.min(b), a.max(b));
        loops.push(row[low + 1..high].to_vec());
        loops.push([&row[high + 1..], &row[..low]].concat());
    } else {
        let mut row = after(&loops[r], a);
        row.extend(after(&loops[q], b));
        loops[r] = row;
        loops.swap_remove(q);
    }
    loops.retain(|row| !row.is_empty());
}

/// A boundary along the pieces that its edges were cut into.
pub(crate) fn darts(row: &[Use], parts: &[Vec<usize>]) -> Vec<Dart> {
    let mut out = Vec::new();
    for u in row {
        let run = parts[u.edge].iter().map(|piece| Dart {
            piece: *piece,
            forward: u.forward,
        });
        if u.forward {
            out.extend(run);
        } else {
            out.extend(run.rev());
        }
    }
    out
}

/// Makes one edge of two in one place that are each short of what the other
/// has too much of. Where walls that lie back to back are gone, the faces that
/// went on into them are left with an edge each along one line.
fn weld(faces: &mut [Face], pieces: &[Piece]) {
    let mut open: BTreeMap<[usize; 2], Vec<(usize, i32)>> = BTreeMap::new();
    for (edge, over) in balance(faces, pieces.len()).into_iter().enumerate() {
        if over != 0 {
            let [a, b] = pieces[edge].ends;
            open.entry([a.min(b), a.max(b)])
                .or_default()
                .push((edge, over));
        }
    }
    // The edge that stands for each welded one, and whether it runs its way.
    let mut stands: BTreeMap<usize, (usize, bool)> = BTreeMap::new();
    for row in open.values() {
        for (i, &(edge, over)) in row.iter().enumerate() {
            if stands.contains_key(&edge) {
                continue;
            }
            let other = row[i + 1..].iter().find_map(|&(other, more)| {
                let same = runs_with(&pieces[other], &pieces[edge], 0.0)?;
                let fits = over == if same { -more } else { more };
                (fits && !stands.contains_key(&other)).then_some((other, same))
            });
            if let Some((other, same)) = other {
                stands.insert(other, (edge, same));
            }
        }
    }
    for u in faces.iter_mut().flat_map(|f| f.loops.iter_mut().flatten()) {
        if let Some(&(edge, same)) = stands.get(&u.edge) {
            u.edge = edge;
            u.forward = u.forward == same;
        }
    }
}

/// How many more uses each edge has one way than the other.
fn balance(faces: &[Face], edges: usize) -> Vec<i32> {
    let mut uses = vec![0i32; edges];
    for u in faces.iter().flat_map(|f| f.loops.iter().flatten()) {
        uses[u.edge] += if u.forward { 1 } else { -1 };
    }
    uses
}

/// An edge that does not have as many uses one way as the other.
fn open_edge(solid: &Solid) -> Option<usize> {
    let uses = balance(solid.faces(), solid.edges().len());
    uses.iter().position(|n| *n != 0)
}

/// Whether a corner already on a curve is the contact of the curve with a
/// surface at a place on it: from the one to the other the curve keeps within a
/// touch of the surface.
fn grazes(
    curve: &Curve,
    t: f64,
    known: &[(f64, usize)],
    surface: &Surface,
    within: f64,
    dec: &mut Decider,
) -> Result<bool, Refusal> {
    for (own, _) in known {
        let range = [own.min(t), own.max(t)];
        // A stretch that bends off the surface by a touch is no longer than
        // this on anything of the size of a part.
        if curve.length(range) <= 1.0 && along_surface(curve, range, surface, within, dec)? {
            return Ok(true);
        }
    }
    Ok(false)
}

/// The corners on a shared curve, by its parameter.
fn on_curve(net: &Net<'_>, shares: &Shares) -> Vec<(f64, usize)> {
    let e = &shares.edge;
    let [low, high] = e.range;
    let speed = |t: f64| norm(e.curve.at(t).1).max(1e-300);
    let mut at: Vec<(f64, usize)> = Vec::new();
    for (i, v) in net.paving.vertices.iter().enumerate() {
        let loose = 10.0 * JOIN + 2.0 * v.tol;
        if !shares
            .chords
            .bounds
            .grown(loose + 4.0 * FIT_STRAY / 1e-3)
            .holds(v.p)
        {
            continue;
        }
        let reach = loose + aside_at(net.read.solid, shares.faces, &e.curve, v.p);
        let (_, start) = shares.chords.nearest(v.p);
        let t = e.curve.refine(v.p, start, Some(e.range));
        let mut own = Vec::new();
        if dist(e.curve.point(t), v.p) <= reach {
            own.push(t);
        }
        // A curve may come back to the corner it left.
        for end in [low, high] {
            if dist(e.curve.point(end), v.p) <= reach {
                own.retain(|t| (t - end).abs() * speed(end) > 4.0 * reach);
                own.push(end);
            }
        }
        at.extend(own.into_iter().map(|t| (t, i)));
    }
    at
}

/// A closed curve started again at a corner on it, so that no end of it is a
/// little beside the corner. Where there is none it starts half way round: a
/// search that found it began at the border of a surface, and an edge that ends
/// beside a border goes a last little way over it.
fn rolled(net: &Net<'_>, shares: &Shares) -> Option<Shares> {
    let e = &shares.edge;
    let [low, high] = e.range;
    let corner = net
        .paving
        .vertices
        .iter()
        .filter(|v| shares.chords.bounds.grown(10.0 * JOIN + v.tol).holds(v.p))
        .filter_map(|v| {
            let (_, start) = shares.chords.nearest(v.p);
            let t = e.curve.refine(v.p, start, Some(e.range));
            let gap = dist(e.curve.point(t), v.p);
            (gap <= 10.0 * JOIN + 2.0 * v.tol).then_some((gap, t))
        })
        .min_by(|a, b| a.0.total_cmp(&b.0));
    let t = corner.map_or(0.5 * (low + high), |(_, t)| t);
    let near = 1e-12 * (high - low);
    let (curve, range) = match &*e.curve {
        Curve::Spline(s) if t > low + near && t < high - near => {
            let s = s.rolled(t);
            let range = s.domain();
            (Arc::new(Curve::Spline(s)), range)
        }
        Curve::Ellipse { .. } => (Arc::clone(&e.curve), [t, t + high - low]),
        _ => return None,
    };
    let edge = Edge {
        curve,
        range,
        ends: e.ends,
        tol: e.tol,
    };
    Some(Shares {
        faces: shares.faces,
        chords: Chords::of(&edge, shares.chords.sag),
        edge,
        closed: true,
    })
}

/// How far to the side of a piece of an edge the curve of two faces may run
/// and be that edge. An edge is stored with how far it is from each of its two
/// faces. From the curve in which the two meet it can be farther: by rule T8
/// as far as that distance over the sine of half the angle between the faces.
/// Nothing for a piece that is no edge of these two faces: it has no tolerance,
/// or its middle lies off one of them.
fn loose(surfaces: [&Surface; 2], piece: &Piece) -> f64 {
    if piece.tol <= 0.0 {
        return 0.0;
    }
    let feet = surfaces.map(|surface| surface.foot(piece.middle(), None));
    if feet
        .iter()
        .any(|foot| foot.signed.abs() > piece.tol + 4.0 * JOIN)
    {
        return 0.0;
    }
    let [m, n] = feet.map(|foot| foot.normal);
    let half = 0.5 * norm(sub(m, n)).min(norm(add(m, n)));
    if half < LINE_ACROSS {
        return 0.0;
    }
    crate::meet::meeting::along(piece.tol, half, 0.0) - piece.tol
}

/// Cuts a shared curve at the corners on it and gives the parts inside both
/// faces to them. `parts` are the pieces of each edge.
fn cut_curve(
    net: &mut Net<'_>,
    shares: &Shares,
    parts: &[Vec<usize>],
    pieces: &mut Vec<Piece>,
    inner: &mut [BTreeSet<usize>],
) -> Result<(), Refusal> {
    let solid = net.read.solid;
    let rolled = shares.closed.then(|| rolled(net, shares)).flatten();
    let shares = rolled.as_ref().unwrap_or(shares);
    let e = &shares.edge;
    let [low, high] = e.range;
    let speed = |t: f64| norm(e.curve.at(t).1).max(1e-300);
    let mut at = on_curve(net, shares);
    if shares.closed {
        // The curve begins somewhere, and that is a corner until the pieces
        // are joined again.
        for end in [low, high] {
            if at.iter().all(|(t, _)| (t - end).abs() * speed(end) > JOIN) {
                let v = net.vertex_at(e.curve.point(end), 0.0);
                at.push((end, v));
            }
        }
    }
    at.sort_by(|a, b| a.0.total_cmp(&b.0));
    at.dedup_by(|b, a| a.1 == b.1 && (b.0 - a.0) * speed(a.0) <= 40.0 * JOIN);
    for pair in at.windows(2) {
        let ([from, to], ends) = ([pair[0].0, pair[1].0], [pair[0].1, pair[1].1]);
        // The middle first, then ever finer: one point clear of the boundaries
        // tells for the whole part.
        let told = |face: usize| {
            (1..=4).find_map(|depth: i32| {
                let n = 1 << depth;
                (1..n).step_by(2).find_map(|k| {
                    let p = e
                        .curve
                        .point(from + (to - from) * f64::from(k) / f64::from(n));
                    match net.read.beside(face, p, CONTACT) {
                        Place::In => Some(true),
                        Place::Out => Some(false),
                        Place::On(_) => None,
                    }
                })
            })
        };
        if shares.faces.iter().any(|f| told(*f) != Some(true)) {
            continue;
        }
        let piece = Piece {
            curve: Arc::clone(&e.curve),
            range: [from, to],
            ends,
            tol: 0.0,
        };
        if piece.length() <= 2.0 * JOIN {
            continue;
        }
        let off = aside_at(solid, shares.faces, &e.curve, piece.middle());
        // Where three faces share one line, it is one piece of all three. And
        // where the curve runs along an edge that one of the two faces has, or
        // that is laid in one, as near as that edge may be to their curve, it is
        // that edge: decided here once for both faces, so that no face is cut
        // along the edge and along a second copy of it.
        let [a, b] = shares.faces;
        let surfaces = shares.faces.map(|f| &*solid.faces()[f].surface);
        let edges = |f: usize| {
            let uses = solid.faces()[f].loops.iter().flatten();
            uses.flat_map(|u| parts[u.edge].iter().copied())
        };
        let there = inner[a]
            .iter()
            .chain(&inner[b])
            .copied()
            .chain(edges(a))
            .chain(edges(b))
            .find(|i| {
                let other = &pieces[*i];
                let between =
                    other.ends == piece.ends || other.ends == [piece.ends[1], piece.ends[0]];
                between && runs_with(&piece, other, off.max(loose(surfaces, other))).is_some()
            });
        let own = there.unwrap_or(pieces.len());
        if there.is_none() {
            pieces.push(piece);
        }
        inner[a].insert(own);
        inner[b].insert(own);
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn line(from: V, to: V, ends: [usize; 2]) -> Piece {
        let long = dist(from, to);
        Piece {
            curve: Arc::new(Curve::Line {
                o: from,
                d: sub(to, from).map(|x| x / long),
            }),
            range: [0.0, long],
            ends,
            tol: 0.0,
        }
    }

    /// Two walls that lie back to back each lay an edge along one line of the
    /// face they end on, and a wall may lay one where the face has its own.
    #[test]
    fn a_face_is_cut_once_along_pieces_that_lie_in_one_place() {
        let [a, b, c] = [[0.0, 0.0, 0.0], [4.0, 0.0, 0.0], [4.0, 3.0, 0.0]];
        let pieces = [
            line(a, b, [0, 1]),
            line(b, a, [1, 0]),
            line(b, c, [1, 2]),
            line(c, b, [2, 1]),
            line(a, c, [0, 2]),
        ];
        let own = BTreeSet::from([0]);
        let cuts = BTreeSet::from([0, 1, 2, 3, 4]);
        assert_eq!(once(&pieces, &own, &cuts), [2, 4]);
    }

    /// An edge of a file that is 3.49e-5 mm from each of its two faces, which
    /// meet at 63 degrees, may be 6.7e-5 mm from the curve in which they meet.
    /// That curve, 4.9e-5 mm from the edge at its middle, is the edge again.
    #[test]
    fn the_curve_of_two_faces_is_their_loose_edge_again() {
        let [a, b] = [[0.0, 0.0, 0.0], [4.0, 0.0, 0.0]];
        let mut edge = line(a, b, [0, 1]);
        edge.tol = 3.49e-5;
        // An arc through both ends that rises 4.9e-5 over the line between them.
        let rise = 4.9e-5;
        let radius = (4.0 + rise * rise) / (2.0 * rise);
        let centre = [2.0, rise - radius, 0.0];
        let frame = Frame::new(centre, [0.0, 0.0, 1.0], Some([1.0, 0.0, 0.0])).expect("a frame");
        let half = (2.0 / radius).asin();
        let quarter = std::f64::consts::FRAC_PI_2;
        let curve = Piece {
            curve: Arc::new(Curve::circle(frame, radius)),
            range: [quarter - half, quarter + half],
            ends: [1, 0],
            tol: 0.0,
        };
        // Two flat faces through the edge, 63 degrees between their normals.
        let lean = 63.0_f64.to_radians();
        let flat = |normal: V| {
            Surface::Plane(Frame::new([0.0; 3], normal, Some([1.0, 0.0, 0.0])).expect("a frame"))
        };
        let faces = [flat([0.0, 0.0, 1.0]), flat([0.0, lean.sin(), lean.cos()])];
        let aside = loose([&faces[0], &faces[1]], &edge);
        assert!((aside - 3.19e-5).abs() < 1e-7, "{aside}");
        // By the edge's own tolerance alone the two are two, by rule T8 one.
        assert_eq!(runs_with(&curve, &edge, 0.0), None);
        assert_eq!(runs_with(&curve, &edge, aside), Some(false));
        // The curve has no tolerance and so no way to the side, and an edge
        // that lies off one of the faces is not theirs.
        assert_eq!(loose([&faces[0], &faces[1]], &curve), 0.0);
        let mut off = line([0.0, 0.0, 1.0], [4.0, 0.0, 1.0], [0, 1]);
        off.tol = 3.49e-5;
        assert_eq!(loose([&faces[0], &faces[1]], &off), 0.0);
    }
}
