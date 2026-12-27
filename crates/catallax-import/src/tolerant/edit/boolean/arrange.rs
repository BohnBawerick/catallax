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

use super::*;

/// The corners and cuts found so far.
struct Net<'a> {
    read: Read<'a>,
    vertices: Vec<Vertex>,
    /// Points on each edge: the parameter and the vertex.
    paves: Vec<Vec<(f64, usize)>>,
    /// Faces whose surface each edge lies in, and the stretch that does.
    lies: Vec<Vec<Lie>>,
}

impl Net<'_> {
    /// The vertex at a point: one already there, or a new one.
    fn vertex_at(&mut self, p: V, tol: f64) -> usize {
        let near = self
            .vertices
            .iter()
            .enumerate()
            .map(|(i, v)| (dist(v.p, p), i))
            .filter(|(gap, i)| *gap <= JOIN + tol + self.vertices[*i].tol)
            .min_by(|a, b| a.0.total_cmp(&b.0));
        if let Some((gap, v)) = near {
            self.vertices[v].tol = self.vertices[v].tol.max(gap);
            return v;
        }
        self.vertices.push(Vertex { p, tol });
        self.vertices.len() - 1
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
            .vertices
            .iter()
            .enumerate()
            .map(|(i, v)| (dist(v.p, p), i))
            .filter(|(gap, i)| *gap <= widest && same(&self.vertices[*i]))
            .min_by(|a, b| a.0.total_cmp(&b.0));
        match near {
            Some((gap, v)) => {
                self.vertices[v].tol = self.vertices[v].tol.max(gap);
                v
            }
            None => self.vertex_at(p, 0.0),
        }
    }

    fn pave(&mut self, edge: usize, t: f64, v: usize) {
        if self.paves[edge].iter().any(|(_, w)| *w == v) {
            return;
        }
        let gap = dist(
            self.read.solid.edges[edge].curve.point(t),
            self.vertices[v].p,
        );
        self.vertices[v].tol = self.vertices[v].tol.max(gap);
        self.paves[edge].push((t, v));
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
    let surfaces = faces.map(|f| Arc::clone(&solid.faces[f].surface));
    aside(curve, &surfaces, p)
}

/// Cuts faces along each other and joins the parts that `keep` keeps into a
/// closed solid. `apart` tells pairs that are known not to cross, and `laid`
/// the edges that lie in a face beside those of its own. `keep` is
/// given a face and points inside one part of it, those with the most room
/// first. With the solid comes the face each of its faces is a part of.
/// `None` where no part is kept.
#[allow(clippy::type_complexity)]
pub(in crate::tolerant::edit) fn arrange(
    sheets: &Solid,
    apart: &dyn Fn(usize, usize) -> bool,
    laid: &[(usize, usize)],
    keep: &mut dyn FnMut(usize, &[V], &mut Decider) -> Result<bool, Refusal>,
    dec: &mut Decider,
) -> Result<Option<(Solid, Vec<usize>)>, Refusal> {
    let count = sheets.faces.len();
    let mut net = Net {
        read: Read::new(sheets, dec)?,
        vertices: sheets.vertices.clone(),
        paves: sheets
            .edges
            .iter()
            .map(|e| vec![(e.range[0], e.ends[0]), (e.range[1], e.ends[1])])
            .collect(),
        lies: vec![Vec::new(); sheets.edges.len()],
    };
    // Edges that lie in one face cross each other there.
    for (i, &(a, face)) in laid.iter().enumerate() {
        for &(b, _) in laid[i + 1..].iter().filter(|(b, f)| *f == face && *b != a) {
            dec.charge_work(4)?;
            let edges = [a, b].map(|e| &sheets.edges[e]);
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
    for edge in 0..sheets.edges.len() {
        let e = &sheets.edges[edge];
        let reach = JOIN + e.tol;
        let users: Vec<usize> = net.read.users[edge].iter().map(|u| u.0).collect();
        if users.is_empty() {
            continue;
        }
        let bounds = net.read.chords[edge].bounds.grown(reach);
        for face in 0..count {
            if users.iter().any(|own| *own == face || apart(*own, face))
                || !bounds.meets(&net.read.boxes[face])
            {
                continue;
            }
            dec.charge_work(1)?;
            let surface = &sheets.faces[face].surface;
            for hit in roots::crossings(&e.curve, e.range, surface, reach, dec)? {
                if hit.covers(e.range) || lying(&e.curve, hit.over, surface, reach) {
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
        let e = &sheets.edges[edge];
        let reach = JOIN + e.tol;
        let p = e.curve.point(t);
        if !net.within(face, p, reach) {
            continue;
        }
        let surface = &sheets.faces[face].surface;
        if steep.is_finite()
            && grazes(&e.curve, t, &net.paves[edge], surface, reach.max(CONTACT), dec)?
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
    // The curves that pairs of faces share.
    let mut all: Vec<Shares> = Vec::new();
    for a in 0..count {
        for b in a + 1..count {
            if apart(a, b) || !net.read.boxes[a].grown(JOIN).meets(&net.read.boxes[b]) {
                continue;
            }
            dec.charge_work(10)?;
            let common = net.read.boxes[a].overlap(&net.read.boxes[b]);
            let (s, t) = (&*sheets.faces[a].surface, &*sheets.faces[b].surface);
            // Two faces in one surface share no curve. Their boundaries, which
            // other faces cut, are what parts them.
            if Arc::ptr_eq(&sheets.faces[a].surface, &sheets.faces[b].surface)
                || s.same_over(t, &common.grown(JOIN), CONTACT) == Some(true)
            {
                continue;
            }
            let both = |v: &Vertex| {
                common.grown(JOIN + v.tol).holds(v.p)
                    && [s, t]
                        .iter()
                        .all(|s| s.foot(v.p, None).signed.abs() <= 2.0 * JOIN + v.tol)
            };
            let known: Vec<V> = net
                .vertices
                .iter()
                .filter(|v| both(v))
                .map(|v| v.p)
                .collect();
            let bounds = common.grown(1e-3 + 1e-3 * common.size());
            let xt = std::time::Instant::now(); // XPROBE
            let shared = sections(s, t, &bounds, &known, dec)?;
            if xt.elapsed().as_secs_f64() > 0.3 { eprintln!("XPROBE slow pair {a} {b} {:?} {} {}", xt.elapsed(), format!("{s:?}").chars().take(300).collect::<String>(), format!("{t:?}").chars().take(300).collect::<String>()); } // XPROBE
            for p in shared.corners {
                if [a, b].iter().all(|f| net.within(*f, p, JOIN)) {
                    net.contact_at(p, [s, t]);
                }
            }
            for section in shared.curves {
                let edge = Edge {
                    curve: Arc::new(section.curve),
                    range: section.range,
                    ends: [0, 0],
                    tol: 0.0,
                };
                let chords = Chords::of(&edge, net.read.chords.first().map_or(1e-3, |c| c.sag));
                all.push(Shares {
                    faces: [a, b],
                    edge,
                    chords,
                    closed: section.closed,
                });
            }
        }
    }
    // Where a third face goes through a shared curve, three curves meet.
    for shares in &all {
        let [a, b] = shares.faces;
        let e = &shares.edge;
        for face in (0..count).filter(|f| *f != a && *f != b) {
            if !shares
                .chords
                .bounds
                .grown(CONTACT)
                .meets(&net.read.boxes[face])
                || apart(a, face)
                || apart(b, face)
            {
                continue;
            }
            dec.charge_work(1)?;
            let surface = Arc::clone(&sheets.faces[face].surface);
            for hit in roots::crossings(&e.curve, e.range, &surface, CONTACT, dec)? {
                let ends = if lying(&e.curve, hit.over, &surface, CONTACT) {
                    hit.over.to_vec()
                } else {
                    vec![hit.t]
                };
                for t in ends {
                    let known = on_curve(&net, shares);
                    if hit.t.total_cmp(&t).is_eq()
                        && grazes(&e.curve, t, &known, &surface, CONTACT, dec)?
                    {
                        continue;
                    }
                    let p = e.curve.point(t);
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
        }
    }
    // Every corner is known. The edges are cut, then the shared curves.
    let mut pieces: Vec<Piece> = Vec::new();
    let mut parts: Vec<Vec<usize>> = Vec::new();
    for (e, paves) in sheets.edges.iter().zip(&mut net.paves) {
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
        cut_curve(&mut net, shares, &mut pieces, &mut inner)?;
    }
    // Cut the faces, and ask of each part whether it stays.
    let mut out = Solid {
        vertices: net.vertices.clone(),
        edges: pieces
            .iter()
            .map(|p| Edge {
                curve: Arc::clone(&p.curve),
                range: p.range,
                ends: p.ends,
                tol: p.tol,
            })
            .collect(),
        ..Solid::default()
    };
    let mut sources = Vec::new();
    for (face, cuts) in inner.iter().enumerate() {
        let f = &sheets.faces[face];
        let rows: Vec<Vec<Dart>> = f
            .loops
            .iter()
            .map(|row| {
                row.iter()
                    .flat_map(|u| {
                        let mut run: Vec<Dart> = parts[u.edge]
                            .iter()
                            .map(|piece| Dart {
                                piece: *piece,
                                forward: u.forward,
                            })
                            .collect();
                        if !u.forward {
                            run.reverse();
                        }
                        run
                    })
                    .collect()
            })
            .filter(|row: &Vec<Dart>| !row.is_empty())
            .collect();
        let cuts: Vec<usize> = cuts.iter().copied().collect();
        dec.charge_work(1 + 4 * cuts.len() as u64)?;
        let found = regions(
            &net.read,
            0,
            face,
            &rows,
            &cuts,
            &pieces,
            of_edges,
            &net.vertices,
            &f.points,
            true,
        );
        if let Err(e) = &found { // XPROBE
            eprintln!("XPROBE regions of {face} {:?}: {e:?}", f.surface); // XPROBE
            let near: Vec<f64> = e.detail.split('(').nth(1).unwrap_or("").split(')').next().unwrap_or("").split(',').filter_map(|x| x.trim().parse().ok()).collect(); // XPROBE
            if near.len() == 3 { for (k, p) in pieces.iter().enumerate() { let own = cuts.contains(&k) || rows.iter().flatten().any(|d| d.piece == k); for t in p.range { let q = p.curve.point(t); if own && dist(q, [near[0], near[1], near[2]]) < 2e-3 { eprintln!("XPROBE  piece {k} inner {} ends {:?} {:?} -> {:?} tols {:?}", cuts.contains(&k), p.ends, p.curve.point(p.range[0]), p.curve.point(p.range[1]), p.ends.map(|v| net.vertices[v].tol)); break; } } } } // XPROBE
        } // XPROBE
        let found = found?;
        for region in found {
            let inside = points_in(&net.read, &region);
            if inside.is_empty() {
                return Err(refuse(
                    "tolerant.side",
                    "a part of a moved face is too thin to place",
                ));
            }
            let stays = keep(face, &inside, dec)?;
            eprintln!("XPROBE region of {face} stays {stays} at {:?} loops {:?}", inside[0], region.loops.iter().map(|l| l.iter().map(|d| (d.piece, d.forward, pieces[d.piece].ends)).collect::<Vec<_>>()).collect::<Vec<_>>()); // XPROBE
            if !stays {
                continue;
            }
            sources.push(face);
            out.faces.push(Face {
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
            });
        }
    }
    if out.faces.is_empty() {
        return Ok(None);
    }
    if let Some(piece) = open_edge(&out) {
        for (i, f) in out.faces.iter().enumerate() { for u in f.loops.iter().flatten() { let mut n = 0i32; for w in out.faces.iter().flat_map(|f| f.loops.iter().flatten()) { if w.edge == u.edge { n += if w.forward { 1 } else { -1 }; } } if n != 0 { eprintln!("XPROBE open edge {} of sheet {} ends {:?} {:?} {:?}", u.edge, sources[i], out.edges[u.edge].ends, out.edges[u.edge].curve.point(out.edges[u.edge].range[0]), out.edges[u.edge].curve.point(out.edges[u.edge].range[1])); } } } // XPROBE
        for s in &all {
            let c = &s.edge;
            let n = pieces[of_edges..]
                .iter()
                .filter(|p| Arc::ptr_eq(&p.curve, &c.curve))
                .count();
            eprintln!(
                "XPROBE curve {:?} closed {} {:?} -> {:?} pieces {n}",
                s.faces,
                s.closed,
                c.curve.point(c.range[0]),
                c.curve.point(c.range[1])
            );
        } // XPROBE
        for (i, f) in sheets.faces.iter().enumerate() {
            eprintln!(
                "XPROBE face {i} {} kept {} box {:?} {:?}",
                format!("{:?}", f.surface)
                    .chars()
                    .take(12)
                    .collect::<String>(),
                sources.iter().filter(|s| **s == i).count(),
                net.read.boxes[i].low,
                net.read.boxes[i].high
            );
        } // XPROBE
        let p = pieces[piece].middle();
        return Err(refuse(
            "tolerant.section",
            format!(
                "the moved faces do not close near ({:.3}, {:.3}, {:.3})",
                p[0], p[1], p[2]
            ),
        ));
    }
    finish(&mut out, dec)?;
    Ok(Some((out, sources)))
}

/// An edge that does not have as many uses one way as the other.
fn open_edge(solid: &Solid) -> Option<usize> {
    let mut uses = vec![0i32; solid.edges.len()];
    for u in solid.faces.iter().flat_map(|f| f.loops.iter().flatten()) {
        uses[u.edge] += if u.forward { 1 } else { -1 };
    }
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
    for (i, v) in net.vertices.iter().enumerate() {
        let loose = 10.0 * JOIN + 2.0 * v.tol;
        if !shares
            .chords
            .bounds
            .grown(loose + 4.0 * FIT / 1e-3)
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

/// Cuts a shared curve at the corners on it and gives the parts inside both
/// faces to them.
fn cut_curve(
    net: &mut Net<'_>,
    shares: &Shares,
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
        // Where three faces share one line, it is one piece of all three.
        let [a, b] = shares.faces;
        let there = inner[a]
            .iter()
            .chain(&inner[b])
            .copied()
            .find(|i| runs_with(&piece, &pieces[*i], off).is_some());
        let own = there.unwrap_or(pieces.len());
        if there.is_none() {
            pieces.push(piece);
        }
        inner[a].insert(own);
        inner[b].insert(own);
    }
    Ok(())
}
