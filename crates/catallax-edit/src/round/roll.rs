//! The pieces of a run, and the ball rolled along its own way where the edge
//! does not say well where it is.
//!
//! A strip is made of sections. Sections square to the edge serve well where the
//! ball's centre keeps about the edge's own pace. Beside a bend that is little
//! wider than the ball they do not. The planes square to the edge crowd there
//! and cross each other before they reach the centre, though the ball has room
//! to go round. There it is rolled along the way of its own centre, which is
//! square to both contacts at every place, and the sections are square to that.

use std::collections::BTreeSet;
use std::sync::Arc;

use crate::close::{ROUND_BRIEF, STRIP_NEXT, STRIP_SMOOTH};
use catallax_numbers::{Decider, Refusal};

use crate::geom::{Curve, Node, Spline, V, along, dist, dot, mul, sub};
use crate::round::blend::Blend;
use crate::round::sheet::{Run, turn_at};
use crate::round::strip::{
    Path, Rests, Section, Side, Start, Stretch, Support, Supports, beyond, rolls_on, settle, spine,
    stretches,
};

/// One strip of a run.
pub(crate) struct Piece<'a> {
    pub side: Side<'a>,
    pub range: [f64; 2],
    pub forward: bool,
    pub link: usize,
}

impl Piece<'_> {
    /// The end of the range that is before or after, the way the run goes.
    pub fn end(&self, after: bool) -> usize {
        usize::from(self.forward == after)
    }

    /// The middle of the strip at the middle of its range, or else the place on
    /// the edge there.
    pub fn middle(&self) -> V {
        let t = 0.5 * (self.range[0] + self.range[1]);
        let edge = || spine(self.side.curve(), t).0;
        self.side.section(t).map_or_else(edge, |s| s.m)
    }

    /// The way the run goes at a place of the piece.
    fn ahead(&self, t: f64) -> V {
        let (_, d) = spine(self.side.curve(), t);
        if self.forward { d } else { mul(d, -1.0) }
    }
}

/// Where a ball stops, and why.
#[derive(Clone)]
pub(crate) struct Halt {
    pub at: V,
    pub why: &'static str,
}

/// A run in pieces.
pub(crate) struct Pieces<'a> {
    pub all: Vec<Piece<'a>>,
    /// The links that have no strip.
    pub lost: Vec<usize>,
    /// Where the ball stopped first, for a link that has none.
    pub halt: Option<Halt>,
}

/// A link as it was read: one stretch of it, or none where it has no strip.
struct Item<'a> {
    link: usize,
    piece: Option<Piece<'a>>,
    clear: bool,
}

/// The strips of a run without some of its links.
pub(crate) fn pieces<'a>(
    supports: &'a Supports<'a>,
    run: &Run,
    gone: &BTreeSet<usize>,
    blend: Blend,
    dec: &mut Decider,
) -> Result<Pieces<'a>, Refusal> {
    let mut items: Vec<Item<'a>> = Vec::new();
    let mut halt = None;
    for (n, link) in run.links.iter().enumerate() {
        if gone.contains(&n) {
            continue;
        }
        let side = Side::new(supports, link.edge, link.faces, blend).ok_or_else(|| {
            crate::solid::refuse(
                blend.code("fillet.tolerant-support", "chamfer.tolerant-support"),
                "the edge's two faces run on smoothly, so there is no corner to replace",
            )
        })?;
        match stretches(&side, dec)? {
            Rests::On(mut all) => {
                if !link.forward {
                    all.reverse();
                }
                items.extend(all.into_iter().map(|Stretch { side, range, clear }| Item {
                    link: n,
                    piece: Some(Piece {
                        side,
                        range,
                        forward: link.forward,
                        link: n,
                    }),
                    clear,
                }));
            }
            Rests::Off(at) => {
                halt.get_or_insert(Halt {
                    at,
                    why: "the ball or bevel is too large for the faces there",
                });
                items.push(Item {
                    link: n,
                    piece: None,
                    clear: false,
                });
            }
        }
    }
    if blend.ball().is_some() && items.iter().any(|item| !item.clear) {
        items = rolled(supports, run, items, &mut halt, dec)?;
    }
    let mut lost: Vec<usize> = items
        .iter()
        .filter(|item| item.piece.is_none())
        .map(|item| item.link)
        .collect();
    lost.dedup();
    Ok(Pieces {
        all: items.into_iter().filter_map(|item| item.piece).collect(),
        lost,
        halt,
    })
}

/// Rolls the ball along its own way over every item whose edge does not say well
/// where it is, from the clear one before to the clear one after.
///
/// That takes edges that go on into each other. A corner, or the free end of a
/// run, ends the strips beside it by the edge there.
fn rolled<'a>(
    supports: &'a Supports<'a>,
    run: &Run,
    mut items: Vec<Item<'a>>,
    halt: &mut Option<Halt>,
    dec: &mut Decider,
) -> Result<Vec<Item<'a>>, Refusal> {
    let count = run.links.len();
    let turns =
        |a: usize, b: usize| turn_at(supports.read, &run.links[a], &run.links[b]) > STRIP_SMOOTH;
    // Whether the item after one, round the end of a closed run, goes on from it.
    let len = items.len();
    let mut joined: Vec<bool> = (0..len)
        .map(|i| {
            let last = i + 1 == len;
            let (a, b) = (items[i].link, items[(i + 1) % len].link);
            (!last || run.closed) && ((a == b && !last) || ((a + 1) % count == b && !turns(a, b)))
        })
        .collect();
    // A closed run is read from a clear item on.
    if run.closed
        && let Some(first) = items.iter().position(|item| item.clear)
    {
        items.rotate_left(first);
        joined.rotate_left(first);
    }
    if items.iter().all(|item| !item.clear) {
        if joined.contains(&false) {
            return Ok(items);
        }
        // No item is clear. The ball goes all the way round, from any place
        // where it rests.
        let Some((n, from)) = items.iter().enumerate().find_map(|(n, item)| {
            let link = &run.links[item.link];
            Some((n, Stand::any(supports, link, item.piece.as_ref())?))
        }) else {
            return Ok(items);
        };
        items.rotate_left(n);
        let links: Vec<usize> = items.iter().map(|item| item.link).collect();
        let roll = Roll::over(supports, run, &links, from.radius);
        return Ok(match roll.round(&from, &from, dec)? {
            Ok(parts) => roll.items(parts, &from),
            Err(why) => {
                *halt = Some(why);
                items
            }
        });
    }
    let clear: Vec<bool> = items.iter().map(|item| item.clear).collect();
    // The stretches of items that are not clear, each between two that are.
    let mut parts: Vec<(usize, usize, Vec<Item<'a>>)> = Vec::new();
    let mut i = 0;
    while i < len {
        if clear[i] {
            i += 1;
            continue;
        }
        let end = (i..len).find(|k| clear[*k]).unwrap_or(len);
        let after = end % len;
        let whole =
            i > 0 && (end < len || run.closed) && (i - 1..end).all(|k| joined[k]) && clear[after];
        let own = |k: usize, after: bool| {
            let piece = items[k].piece.as_ref()?;
            Stand::at(piece, piece.range[piece.end(after)])
        };
        if whole && let (Some(from), Some(to)) = (own(i - 1, true), own(after, false)) {
            let links: Vec<usize> = items[i..end].iter().map(|item| item.link).collect();
            let roll = Roll::over(supports, run, &links, from.radius);
            match roll.round(&from, &to, dec)? {
                Ok(all) => parts.push((i, end, roll.items(all, &from))),
                Err(why) => *halt = Some(why),
            }
        }
        i = end;
    }
    for (from, to, part) in parts.into_iter().rev() {
        items.splice(from..to, part);
    }
    Ok(items)
}

/// A ball at a place: its centre, the way it rolls, its contacts and the faces
/// they are on.
#[derive(Clone)]
struct Stand {
    c: V,
    way: V,
    q: [V; 2],
    on: [Support; 2],
    /// Its radius, and the side of both faces it is on.
    radius: f64,
    ball: f64,
    /// Which way round the two contacts and the way ahead go.
    hand: f64,
}

impl Stand {
    fn of(side: &Side<'_>, on: [Support; 2], section: &Section, ahead: V) -> Option<Self> {
        let way = section.way(1.0)?;
        let hand = 1f64.copysign(dot(way, ahead));
        Some(Self {
            c: section.c,
            way: mul(way, hand),
            q: section.q,
            on,
            radius: side.blend.reach(),
            ball: side.ball,
            hand,
        })
    }

    /// The ball at a place of a piece.
    fn at(piece: &Piece<'_>, t: f64) -> Option<Self> {
        let section = piece.side.section(t)?;
        Self::of(&piece.side, piece.side.on.clone(), &section, piece.ahead(t))
    }

    /// A ball that rests somewhere on a link.
    fn any(
        supports: &Supports<'_>,
        link: &crate::round::sheet::Link,
        piece: Option<&Piece<'_>>,
    ) -> Option<Self> {
        if let Some(piece) = piece {
            return Self::at(piece, 0.5 * (piece.range[0] + piece.range[1]));
        }
        let blend = supports.blend;
        let side = Side::new(supports, link.edge, link.faces, blend)?;
        let e = &supports.read.solid.edges()[link.edge];
        [0.5, 0.25, 0.75, 0.1, 0.9].into_iter().find_map(|share| {
            let t = e.range[0] + share * (e.range[1] - e.range[0]);
            let (faces, start) = side.rests(t, None)?;
            let on = faces.map(|face| supports.of(face));
            let (p, d) = spine(&e.curve, t);
            let c = crate::geom::add(p, start.1[0]);
            let q = on
                .each_ref()
                .map(|on| along(c, on.off(c).1, -side.ball * blend.reach()));
            let section = Section::round(q, c, blend.reach())?;
            let ahead = if link.forward { d } else { mul(d, -1.0) };
            Self::of(&side, on, &section, ahead)
        })
    }

    fn same_faces(&self, other: &Self) -> bool {
        (0..2).all(|i| self.on[i].face == other.on[i].face)
    }
}

/// A stretch of the ball's way on the same two faces, with a place at each end.
type Part = Vec<Stand>;

/// A ball that is rolled over some links of a run.
struct Roll<'a, 'r> {
    supports: &'a Supports<'a>,
    run: &'r Run,
    links: Vec<usize>,
    /// How far it may go before it is taken for lost.
    most: f64,
}

impl<'a, 'r> Roll<'a, 'r> {
    fn over(supports: &'a Supports<'a>, run: &'r Run, links: &[usize], radius: f64) -> Self {
        let mut links = links.to_vec();
        links.dedup();
        let long: f64 = links
            .iter()
            .map(|link| {
                let e = &supports.read.solid.edges()[run.links[*link].edge];
                e.curve.length(e.range)
            })
            .sum();
        // Outside a bend the centre goes farther than the edge, by no more
        // than a turn round it.
        let most = 2.0 * long + 4.0 * std::f64::consts::PI * radius;
        Self {
            supports,
            run,
            links,
            most,
        }
    }

    /// The ball a step ahead, with its centre square to the way it goes now.
    fn step(&self, from: &Stand, h: f64) -> Option<Stand> {
        let over = |_: usize, on: &Support, q: V| {
            let own = |edge: usize| self.run.links.iter().any(|link| link.edge == edge);
            beyond(self.supports.read, on.face, q, &own).map(|face| self.supports.of(face))
        };
        let ahead = along(from.c, from.way, h);
        let mut on = from.on.clone();
        let far = from.ball * from.radius;
        let (q, c) = settle((ahead, from.way), ahead, far, &mut on, &over)?;
        let way = Section::round(q, c, from.radius)?.way(from.hand)?;
        let next = Stand {
            c,
            way,
            q,
            on,
            ..from.clone()
        };
        // Turns of less than this keep a cubic close to the way.
        let gentle = dot(from.way, way) > 0.95;
        (gentle && rolls_on([from.c, from.way], [c, way], from.radius)).then_some(next)
    }

    /// The ball at one place of a very short part, on the faces of the part
    /// beside it. `None` where it does not rest on them there, or where the part
    /// is no short one.
    fn again(&self, part: &Part, k: usize, on: &[Support; 2]) -> Option<Stand> {
        let at = &part[k];
        let long: f64 = part.windows(2).map(|w| dist(w[0].c, w[1].c)).sum();
        if long > ROUND_BRIEF * at.radius {
            return None;
        }
        let mut own = on.clone();
        let far = at.ball * at.radius;
        let (q, c) = settle((at.c, at.way), at.c, far, &mut own, &|_, _, _| None)?;
        let way = Section::round(q, c, at.radius)?.way(at.hand)?;
        // On the face itself, and not on its border or where it is carried on.
        let holds = (0..2).all(|i| {
            let foot = own[i].own.foot(c, None);
            own[i].face == at.on[i].face
                || (foot.signed.abs() - at.radius).abs() < 1e-7 && !own[i].own.at_border(foot.uv)
        });
        (holds && dist(c, at.c) <= STRIP_NEXT).then(|| Stand {
            c,
            way,
            q,
            on: own,
            ..at.clone()
        })
    }

    /// Rolls the ball from one place on until it comes to another.
    fn round(
        &self,
        from: &Stand,
        to: &Stand,
        dec: &mut Decider,
    ) -> Result<Result<Vec<Part>, Halt>, Refusal> {
        let radius = from.radius;
        let halt = |stand: &Stand, why| {
            let at = Section::round(stand.q, stand.c, radius).map_or(stand.c, |s| s.m);
            Ok(Err(Halt { at, why }))
        };
        let mut parts: Vec<Part> = Vec::new();
        let mut part: Part = vec![from.clone()];
        let mut last = from.clone();
        let (mut gone, mut h) = (0.0, 0.25 * radius);
        while gone <= self.most {
            dec.charge_work(16)?;
            // The place it is to come to, if that is within this step. A ball
            // that goes all the way round does not stop where it starts.
            let left = dot(sub(to.c, last.c), last.way);
            let there = left <= h
                && (left > 0.0 || dist(to.c, last.c) <= STRIP_NEXT)
                && dist(to.c, along(last.c, last.way, left)) <= 0.5 * left + STRIP_NEXT
                && dot(last.way, to.way) > 0.7
                && (gone > 0.0 || dist(from.c, to.c) > 0.0);
            let step = if there { left.max(0.0) } else { h };
            let Some(mut next) = self.step(&last, step) else {
                h = 0.5 * step;
                if h < 1e-7 * radius {
                    return halt(&last, "the ball is too large to roll on there");
                }
                continue;
            };
            let mut arrived = there;
            let changed = !next.same_faces(&last);
            if changed {
                // The first change after the last place.
                let (mut low, mut high) = (0.0, step);
                let mut before = last.clone();
                while high - low > 1e-10 * radius {
                    dec.charge_work(16)?;
                    let middle = 0.5 * (low + high);
                    let Some(between) = self.step(&last, middle) else {
                        return halt(&last, "the ball is too large to roll on there");
                    };
                    if between.same_faces(&last) {
                        (low, before) = (middle, between);
                    } else {
                        (high, next) = (middle, between);
                    }
                }
                // At the place it comes to, a contact may lie on a border.
                arrived = there && high >= step;
                if dist(before.c, part[part.len() - 1].c) > 0.0 {
                    part.push(before);
                }
            }
            if arrived && dist(next.c, to.c) > 1e-6 * (1.0 + radius) {
                return halt(
                    &next,
                    "the ball that rolls on past there comes to another place than along the \
                     next edge",
                );
            }
            gone += dist(last.c, next.c);
            last = next;
            if changed {
                let done = std::mem::take(&mut part);
                // Between two faces that the ball may rest on either of, it
                // changes over where it first can.
                if let Some(first) = self.again(&done, 0, &last.on) {
                    part.push(first);
                } else {
                    parts.push(done);
                }
                if parts.len() > 256 {
                    return halt(&last, "the ball goes to and fro between two faces there");
                }
            }
            if part
                .last()
                .is_none_or(|before| dist(before.c, last.c) > 0.0)
            {
                part.push(last.clone());
            }
            if arrived {
                let before = parts.last().map(|before| before[0].on.clone());
                let still = before.and_then(|on| self.again(&part, part.len() - 1, &on));
                match (still, parts.last_mut()) {
                    (Some(still), Some(before)) => before.push(still),
                    _ => parts.push(part),
                }
                return Ok(Ok(parts));
            }
            h = (1.5 * step.max(h)).min(radius);
        }
        halt(&last, "the ball does not come to the next edge")
    }

    /// The pieces that the ball's way makes, each under the name of the edge
    /// whose faces it rests on.
    fn items(&self, parts: Vec<Part>, from: &Stand) -> Vec<Item<'a>> {
        let read = self.supports.read;
        let all: Vec<V> = parts.iter().flatten().map(|stand| stand.c).collect();
        // The farthest that the edges are from the way.
        let mut wide = 0.0f64;
        for link in &self.links {
            let e = &read.solid.edges()[self.run.links[*link].edge];
            for t in e.curve.samples(e.range) {
                let p = e.curve.point(t);
                let near = all.iter().map(|c| dist(*c, p)).fold(f64::MAX, f64::min);
                wide = wide.max(near);
            }
        }
        let mut out: Vec<Item<'a>> = Vec::new();
        for part in parts {
            let mut t = 0.0;
            let mut nodes: Vec<Node<3>> = Vec::with_capacity(part.len());
            for (i, stand) in part.iter().enumerate() {
                if i > 0 {
                    t += dist(part[i - 1].c, stand.c);
                }
                nodes.push(Node {
                    t,
                    p: stand.c,
                    d: [stand.way; 2],
                });
            }
            // What lies between two borders that cross on the way is no strip.
            if t < STRIP_NEXT {
                continue;
            }
            let on = part[0].on.clone();
            let middle = part[part.len() / 2].c;
            let faces = on.each_ref().map(|on| on.face);
            let link = self.links.iter().copied().min_by(|a, b| {
                let rank = |link: &usize| {
                    let own = &self.run.links[*link];
                    let e = &read.solid.edges()[own.edge];
                    let far = e
                        .curve
                        .samples(e.range)
                        .into_iter()
                        .map(|t| dist(e.curve.point(t), middle))
                        .fold(f64::MAX, f64::min);
                    (own.faces != faces, far)
                };
                let (a, b) = (rank(a), rank(b));
                a.0.cmp(&b.0).then(a.1.total_cmp(&b.1))
            });
            let Some(link) = link else { continue };
            let own = &self.run.links[link];
            let blend = self.supports.blend;
            let Some(side) = Side::new(self.supports, own.edge, own.faces, blend) else {
                continue;
            };
            let known: Vec<Start> = nodes
                .iter()
                .map(|node| (node.t, [[0.0; 3], node.d[0]]))
                .collect();
            let path = Path {
                curve: Arc::new(Curve::Spline(Spline::hermite(&nodes))),
                wide,
            };
            out.push(Item {
                link,
                piece: Some(Piece {
                    side: side.along(on, path, known, from.hand),
                    range: [0.0, t],
                    forward: true,
                    link,
                }),
                clear: true,
            });
        }
        out
    }
}
