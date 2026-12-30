//! How far a point near the surface must look to find both sides, proved by boxes.
use super::*;

const EDGES: [[usize; 2]; 6] = [[0, 1], [0, 2], [0, 3], [1, 2], [1, 3], [2, 3]];

/// Each beam's squared distance at the corners of a tetrahedron and the middles of its
/// edges.
fn squares(beams: &[Atom<'_>], corners: &[V; 4]) -> Vec<([f64; 4], [f64; 6])> {
    beams
        .iter()
        .map(|beam| {
            let square = |p: V| match beam.shape {
                Shape::Line { point, along, .. } => {
                    let d = atom::from_line(point, along, p).0;
                    d * d
                }
                _ => unreachable!("beams are lines"),
            };
            (
                corners.map(square),
                EDGES.map(|[i, j]| square(mul(add(corners[i], corners[j]), 0.5))),
            )
        })
        .collect()
}

/// A bound on what one beam's distance is off by as the least of all in a tetrahedron, with
/// the beam's own share from `bend`, for the beam where that is best. What matters is where
/// a distance is at least `from`, and the corners.
pub(super) fn nearly_one(
    beams: &[Atom<'_>],
    corners: &[V; 4],
    from: f64,
    bend: impl Fn(&Atom<'_>) -> f64,
) -> f64 {
    let squares = squares(beams, corners);
    let behind = |i: usize, j: usize| {
        let (own, other) = (&squares[i], &squares[j]);
        let ends: [f64; 4] = std::array::from_fn(|k| own.0[k] - other.0[k]);
        let inner = EDGES
            .iter()
            .enumerate()
            .map(|(k, &[a, b])| 2.0 * (own.1[k] - other.1[k]) - 0.5 * (ends[a] + ends[b]));
        let most = ends.iter().copied().chain(inner).fold(0.0, f64::max);
        let sum = (0..4)
            .map(|k| own.0[k].sqrt() + other.0[k].sqrt())
            .fold(2.0 * from, f64::min);
        if most > 0.0 { most / sum.max(0.0) } else { 0.0 }
    };
    (0..beams.len())
        .map(|i| {
            let most = (0..beams.len())
                .filter(|&j| j != i)
                .map(|j| behind(i, j))
                .fold(0.0, f64::max);
            bend(&beams[i]) + most
        })
        .fold(f64::INFINITY, f64::min)
}

/// Drops every beam that another one is nearer than throughout a tetrahedron. The
/// difference of two squared distances is quadratic, so its Bernstein coefficients, the
/// values at the corners and twice the values at the midpoints less the mean of the
/// ends, enclose it. Beams that join on a face of the tetrahedron differ by zero there.
pub(super) fn least_only(beams: &mut Vec<Atom<'_>>, corners: &[V; 4]) {
    if beams.len() < 2 {
        return;
    }
    let squares = squares(beams, corners);
    let size = squares
        .iter()
        .flat_map(|(c, _)| c)
        .fold(0.0f64, |a, &b| a.max(b));
    let zero = -1e-12 * (1.0 + size);
    let nearer = |i: usize, j: usize| {
        let ends: [f64; 4] = std::array::from_fn(|k| squares[j].0[k] - squares[i].0[k]);
        ends.iter().all(|&x| x >= zero)
            && EDGES.iter().enumerate().all(|(k, &[a, b])| {
                2.0 * (squares[j].1[k] - squares[i].1[k]) - 0.5 * (ends[a] + ends[b]) >= zero
            })
    };
    let mut kept = vec![true; beams.len()];
    for j in 0..beams.len() {
        kept[j] = (0..beams.len()).all(|i| i == j || !kept[i] || !nearer(i, j));
    }
    let mut kept = kept.into_iter();
    beams.retain(|_| kept.next().expect("one mark for each beam"));
}

/// An aligned face near a box that ends material there.
#[derive(Clone, Copy)]
struct Face {
    axis: usize,
    at: f64,
    /// The way out along the axis.
    sense: f64,
}

impl Face {
    fn normal(&self) -> V {
        let mut normal = [0.0; 3];
        normal[self.axis] = self.sense;
        normal
    }
}

/// What to find out about a box.
#[derive(Clone, Copy)]
enum Ask {
    /// Whether its points reach both sides by an error.
    Reach { error: f64, depth: u32, rough: u32 },
    /// Whether a side is there only as a feather.
    Feather,
    /// Whether each side is reached by the error, or is there but too thin for that.
    Thin,
}

/// How often a cube is halved to follow the change of slope.
const DEEP: u32 = 5;
/// Boxes beside the surface are at first left bare when they are halved to this.
const ROUGH: u32 = 3;
/// The share of the whole error below which thin material is not followed.
const FOLLOWED: f64 = 0.3;

/// The functions that must all move the same way, for each way to be on the surface.
type Cases = Vec<Vec<usize>>;

/// What a subtree is near one point: decided, or the cases for going in and out. Those the
/// surface may lie on all have to move by the error. One of `enter` or `leave` that passes
/// zero by the error is enough on its own.
enum Near {
    Decided(bool),
    Open {
        inward: Cases,
        outward: Cases,
        enter: Cases,
        leave: Cases,
    },
}

/// More alternatives than this are left to smaller boxes.
const MOST: usize = 64;

fn unite(parts: Vec<Cases>) -> Cases {
    let mut all: Cases = parts.into_iter().flatten().collect();
    all.sort_unstable();
    all.dedup();
    all
}
fn combine(parts: Vec<Cases>) -> Option<Cases> {
    let mut all: Cases = vec![vec![]];
    for part in parts {
        if all.len() * part.len() > MOST {
            return None;
        }
        all = all
            .iter()
            .flat_map(|a| {
                part.iter().map(move |b| {
                    let mut both = a.clone();
                    both.extend(b);
                    both.sort_unstable();
                    both.dedup();
                    both
                })
            })
            .collect();
    }
    Some(all)
}

/// The functions near one box.
struct Local<'a, 'b> {
    /// The region's own functions, then the beams.
    atoms: Vec<Atom<'a>>,
    values: Vec<f64>,
    own: usize,
    region: &'b Region<'a>,
    pattern: f64,
    /// Beyond this a function cannot change sign within the distance.
    within: f64,
    /// A function is zero somewhere in the box only within this.
    here: f64,
    centre: V,
}

impl Local<'_, '_> {
    fn atom(&self, i: usize) -> Near {
        if self.values[i].abs() > self.within {
            Near::Decided(self.values[i] < 0.0)
        } else {
            let own = vec![vec![i]];
            Near::Open {
                inward: own.clone(),
                outward: own.clone(),
                enter: own.clone(),
                leave: own,
            }
        }
    }
    fn node(&self, node: &region::Node) -> Option<Near> {
        use region::Node;
        match node {
            Node::Decided(inside) => Some(Near::Decided(*inside)),
            Node::Atom(i) => Some(self.atom(*i)),
            Node::Pattern if self.atoms.len() == self.own => {
                Some(Near::Decided(self.pattern < 0.0))
            }
            Node::Pattern => {
                let parts = (self.own..self.atoms.len())
                    .map(|i| (self.values[i], self.atom(i)))
                    .collect();
                self.join(parts, true)
            }
            Node::Least(parts) | Node::Most(parts) => {
                let least = matches!(node, Node::Least(_));
                let parts = parts
                    .iter()
                    .map(|n| {
                        let value = n.value(&self.region.atoms, self.pattern, self.centre);
                        Some((value, self.node(n)?))
                    })
                    .collect::<Option<_>>()?;
                self.join(parts, least)
            }
        }
    }
    /// A union is entered through the one part that is nearest, and left by leaving all
    /// of them. An intersection is the reverse.
    fn join(&self, parts: Vec<(f64, Near)>, least: bool) -> Option<Near> {
        let (mut one, mut all) = (Vec::new(), Vec::new());
        let (mut any, mut each) = (Vec::new(), Vec::new());
        for (value, part) in parts {
            match part {
                Near::Decided(inside) if inside == least => return Some(Near::Decided(least)),
                Near::Decided(_) => (),
                Near::Open {
                    inward,
                    outward,
                    enter,
                    leave,
                } => {
                    let (single, every, some, whole) = if least {
                        (inward, outward, enter, leave)
                    } else {
                        (outward, inward, leave, enter)
                    };
                    any.push(some);
                    each.push(whole);
                    // The surface can lie on this part only if it reaches zero here.
                    let reaches = if least {
                        value <= self.here
                    } else {
                        value >= -self.here
                    };
                    if reaches {
                        one.push(single);
                    }
                    all.push(every);
                }
            }
        }
        if all.is_empty() {
            return Some(Near::Decided(!least));
        }
        let (single, every) = (unite(one), combine(all)?);
        let (some, whole) = (unite(any), combine(each)?);
        Some(if least {
            Near::Open {
                inward: single,
                outward: every,
                enter: some,
                leave: whole,
            }
        } else {
            Near::Open {
                inward: every,
                outward: single,
                enter: whole,
                leave: some,
            }
        })
    }
}

/// What a box shows about the surface in it.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Shown {
    /// Every point near the surface reaches both sides.
    Both,
    /// There is no material, only a touch.
    Empty,
    /// There is no gap, only a touch.
    Full,
    /// The surface is not here, and a smaller box may show that it is within reach.
    Beside,
    Nothing,
}

/// The shortest `v` with `g · v >= b` for every pair, if there is one. It is held by at
/// most three of them, as a sum of their `g` with weights that are not negative.
pub(super) fn shortest(wanted: &[(V, f64)]) -> Option<V> {
    let mut best: Option<V> = None;
    let mut consider = |v: V| {
        if wanted.iter().all(|&(g, b)| dot(g, v) >= b - 1e-9)
            && best.is_none_or(|old| dot(v, v) < dot(old, old))
        {
            best = Some(v);
        }
    };
    for i in 0..wanted.len() {
        let (a, x) = wanted[i];
        let aa = dot(a, a);
        if aa > 0.0 {
            consider(mul(a, x / aa));
        }
        for j in 0..i {
            let (b, y) = wanted[j];
            let normal = cross(a, b);
            let size = dot(normal, normal);
            if size > 1e-18 {
                let (ab, bb) = (dot(a, b), dot(b, b));
                let (s, t) = ((x * bb - y * ab) / size, (y * aa - x * ab) / size);
                if s >= 0.0 && t >= 0.0 {
                    consider(add(mul(a, s), mul(b, t)));
                }
            }
            for &(c, z) in &wanted[..j] {
                let volume = dot(normal, c);
                if volume.abs() > 1e-12 {
                    let v = add(
                        mul(cross(b, c), x / volume),
                        add(mul(cross(c, a), y / volume), mul(normal, z / volume)),
                    );
                    consider(v);
                }
            }
        }
    }
    best
}

/// Weights that bring the sum of the `g` towards zero when no `v` has `g · v >= b` for
/// every pair, by cyclic projection.
fn balance(wanted: &[(V, f64)]) -> Vec<f64> {
    let mut weights = vec![0.0; wanted.len()];
    let mut v = [0.0; 3];
    for _ in 0..400 {
        for (weight, &(g, b)) in weights.iter_mut().zip(wanted) {
            let square = dot(g, g);
            if square > 0.0 {
                let next = f64::max(0.0, *weight + (b - dot(g, v)) / square);
                v = add(v, mul(g, next - *weight));
                *weight = next;
            }
        }
    }
    weights
}

impl<'a> Mesher<'a, '_> {
    /// Proves each place among the cubes once.
    pub(super) fn reached(&mut self, cubes: &[Cube], dec: &mut Decider) -> Result<(), Refusal> {
        for &cube in cubes {
            let (place, fold) = self.place(cube);
            if !self.proofs.contains_key(&place) {
                let proof = self.prove(cube, fold, place.own.is_some(), self.limit, ROUGH, dec)?;
                self.proofs.insert(place, proof);
            }
        }
        Ok(())
    }

    /// Proves a cube again for a mesh that came into a box left bare: with smaller boxes
    /// first, and then for a smaller error.
    pub(super) fn prove_again(
        &mut self,
        entered: &[Cube],
        cubes: &[Cube],
        dec: &mut Decider,
    ) -> Result<(), Refusal> {
        let mut again = std::collections::HashSet::new();
        for &cube in entered {
            let (place, fold) = self.place(cube);
            if !again.insert(place.clone()) {
                continue;
            }
            let Proof { error, rough, .. } = self.proofs[&place];
            let (error, rough) = if rough > 0 {
                (error, rough - 1)
            } else {
                (error * LOWER, 0)
            };
            if error < self.limit * LEAST {
                let [lo, hi] = self.grid.bounds(cube);
                return Err(self.thin(mul(add(lo, hi), 0.5)));
            }
            let proof = self.prove(cube, fold, place.own.is_some(), error, rough, dec)?;
            self.proofs.insert(place, proof);
        }
        for &cube in cubes {
            if again.contains(&self.place(cube).0) {
                self.unchecked.insert(cube);
            }
        }
        Ok(())
    }
    fn thin(&self, at: V) -> Refusal {
        unresolved(&format!(
            "the body has an edge, wall or gap {} too thin for the requested accuracy",
            placed(self.region.place(at))
        ))
    }

    fn prove(
        &mut self,
        cube: Cube,
        fold: Fold,
        single: bool,
        error: f64,
        rough: u32,
        dec: &mut Decider,
    ) -> Result<Proof, Refusal> {
        let [lo, hi] = self.grid.bounds(cube);
        let (centre, half) = (mul(add(lo, hi), 0.5), mul(sub(hi, lo), 0.5));
        let mut proof = Proof {
            error,
            rough,
            bare: Vec::new(),
            sharp: Vec::new(),
        };
        // Work on a cube without copies serves that cube alone, so a smaller error is
        // cheaper there than smaller boxes.
        let least = if single { 0.6 } else { 1.0 } * self.limit;
        if let Some(at) = self.reaches([centre, half], least, DEEP, &mut proof, dec)? {
            return Err(self.thin(at));
        }
        let to_place = |c: &mut V, h: &mut V| {
            *c = fold.to_place(sub(*c, centre));
            *h = fold.to_place(*h).map(f64::abs);
        };
        for part in &mut proof.bare {
            to_place(&mut part.centre, &mut part.half);
        }
        // Boxes smaller than the distance are taken together.
        let mut blocks = std::collections::BTreeMap::<Cube, (V, V, f64)>::new();
        for part in &proof.sharp {
            let block = std::array::from_fn(|i| {
                ((part.centre[i] - lo[i]) / (hi[i] - lo[i]) * 8.0).floor() as i32
            });
            let (low, high) = (sub(part.centre, part.half), add(part.centre, part.half));
            let block = blocks.entry(block).or_insert((low, high, part.error));
            for i in 0..3 {
                block.0[i] = block.0[i].min(low[i]);
                block.1[i] = block.1[i].max(high[i]);
            }
            block.2 = block.2.min(part.error);
        }
        proof.sharp = blocks
            .into_values()
            .map(|(low, high, error)| Sharp {
                centre: mul(add(low, high), 0.5),
                half: mul(sub(high, low), 0.5),
                error,
            })
            .collect();
        for part in &mut proof.sharp {
            to_place(&mut part.centre, &mut part.half);
        }
        Ok(proof)
    }

    /// Hands each box with a smaller error to the cubes within the distance of it.
    pub(super) fn spread(&mut self, cubes: &[Cube]) {
        self.sharp.clear();
        for &cube in cubes {
            let (place, fold) = self.place(cube);
            let [lo, hi] = self.grid.bounds(cube);
            let middle = mul(add(lo, hi), 0.5);
            for part in &self.proofs[&place].sharp {
                let part = Sharp {
                    centre: add(middle, fold.to_cube(part.centre)),
                    half: fold.to_cube(part.half).map(f64::abs),
                    ..*part
                };
                let [from, to] = [-1.0, 1.0].map(|way| -> Cube {
                    std::array::from_fn(|i| {
                        let x = part.centre[i] + way * (part.half[i] + self.distance);
                        let axis = &self.grid.axes[i];
                        axis.first + axis.lines.partition_point(|&line| line < x) as i32 - 1
                    })
                });
                for x in from[0]..=to[0] {
                    for y in from[1]..=to[1] {
                        for z in from[2]..=to[2] {
                            self.sharp.entry([x, y, z]).or_default().push(part);
                        }
                    }
                }
            }
        }
        self.dirty.extend(self.sharp.keys());
        self.unmeasured.extend(self.sharp.keys());
    }

    /// Finds for every part of a box an error with which each point that near the surface
    /// reaches both sides, or says where there is none. A box that can do with a little
    /// less than the error it was first asked for is not divided further if `least` allows
    /// that.
    fn reaches(
        &mut self,
        [centre, half]: [V; 2],
        least: f64,
        depth: u32,
        proof: &mut Proof,
        dec: &mut Decider,
    ) -> Result<Option<V>, Refusal> {
        self.spend(dec)?;
        let ask = |error: f64| Ask::Reach {
            error,
            depth,
            rough: proof.rough,
        };
        let sharp = |error: f64| Sharp {
            centre,
            half,
            error,
        };
        let shown = self.settled(centre, half, ask(proof.error));
        if proof.error < self.limit && !matches!(shown, Shown::Beside | Shown::Nothing) {
            proof.sharp.push(sharp(proof.error));
        }
        match shown {
            Shown::Both => return Ok(None),
            Shown::Empty | Shown::Full => {
                charge(dec)?;
                if self.settled(centre, half, Ask::Thin) != Shown::Both {
                    proof.bare.push(Bare {
                        centre,
                        half,
                        empty: shown == Shown::Empty,
                    });
                }
                return Ok(None);
            }
            Shown::Beside => (),
            Shown::Nothing => {
                // Smaller boxes are for the change of slope; a direction that hardly gains
                // the error calls for a smaller one.
                let shared = least >= self.limit;
                let floor = match depth {
                    0 => LEAST,
                    1 if shared => 0.45,
                    2 | 3 if shared => 0.65,
                    1 | 2 => FOLLOWED,
                    3 => 0.6,
                    _ => 1.0,
                };
                let floor = least.min(floor * self.limit);
                let mut lower = proof.error * LOWER;
                let mut thin = depth > 0;
                while lower >= floor {
                    charge(dec)?;
                    if !thin && lower < FOLLOWED * self.limit {
                        thin = true;
                        if self.settled(centre, half, Ask::Thin) == Shown::Both {
                            return Ok(None);
                        }
                        let shown = self.settled(centre, half, Ask::Feather);
                        if matches!(shown, Shown::Empty | Shown::Full) {
                            proof.bare.push(Bare {
                                centre,
                                half,
                                empty: shown == Shown::Empty,
                            });
                            return Ok(None);
                        }
                    }
                    if self.settled(centre, half, ask(lower)) == Shown::Both {
                        proof.sharp.push(sharp(lower));
                        return Ok(None);
                    }
                    lower *= LOWER;
                }
                if depth == 0 {
                    return Ok(Some(centre));
                }
            }
        }
        let half = mul(half, 0.5);
        for bits in 0..8usize {
            let part = std::array::from_fn(|i| {
                centre[i]
                    + if bits >> i & 1 == 1 {
                        half[i]
                    } else {
                        -half[i]
                    }
            });
            if let Some(at) = self.reaches([part, half], least, depth - 1, proof, dec)? {
                return Ok(Some(at));
            }
        }
        Ok(None)
    }

    /// The midpoints of the cells whose mesh enters a box it may not, and the cubes where
    /// such a cell is already small.
    pub(super) fn entered(
        &mut self,
        cubes: &[Cube],
        dec: &mut Decider,
    ) -> Result<(Vec<Fine>, Vec<Cube>), Refusal> {
        let (mut large, mut small) = (Vec::new(), Vec::new());
        let fresh = std::mem::take(&mut self.unchecked);
        for &cube in cubes {
            if !fresh.contains(&cube) {
                continue;
            }
            if self.region.reduced(self.grid.slab(cube)) != Tree::Curved {
                continue;
            }
            let (place, fold) = self.place(cube);
            let bare = &self.proofs[&place].bare;
            if bare.is_empty() {
                continue;
            }
            let [lo, hi] = self.grid.bounds(cube);
            let middle = mul(add(lo, hi), 0.5);
            let bare: Vec<Bare> = bare
                .iter()
                .map(|part| Bare {
                    centre: add(middle, fold.to_cube(part.centre)),
                    half: fold.to_cube(part.half).map(f64::abs),
                    ..*part
                })
                .collect();
            let mut pending: Vec<_> = roots(cube).map(|root| (root, 0u32)).into();
            while let Some((tetra, depth)) = pending.pop() {
                let (m, parts) = halves(tetra, (depth % 3) as u8);
                if self.divided(m, depth) {
                    pending.extend(parts.map(|t| (t, depth + 1)));
                    continue;
                }
                charge(dec)?;
                if self.enters(&tetra, &bare) {
                    let p = tetra.map(|v| self.grid.point(v));
                    let longest = (0..4)
                        .flat_map(|i| (0..i).map(move |j| length(sub(p[i], p[j]))))
                        .fold(0.0, f64::max);
                    if longest > 0.25 * self.distance && depth < 3 * self.grid.depth {
                        large.push(m);
                    } else {
                        small.push(cube);
                        break;
                    }
                }
            }
        }
        Ok((large, small))
    }

    /// Whether the mesh in a tetrahedron comes into one of the boxes.
    fn enters(&mut self, tetra: &[Fine; 4], bare: &[Bare]) -> bool {
        let values = tetra.map(|v| self.values(v));
        let p = tetra.map(|v| self.grid.point(v));
        let edges = [1, 2, 3].map(|i| sub(p[i], p[0]));
        let volume = dot(edges[0], cross(edges[1], edges[2]));
        let slopes = [0, 1].map(|k| {
            (0..3).fold([0.0; 3], |sum, i| {
                let normal = cross(edges[(i + 1) % 3], edges[(i + 2) % 3]);
                add(sum, mul(normal, (values[i + 1][k] - values[0][k]) / volume))
            })
        });
        bare.iter().any(|bare| {
            if (0..3).any(|i| {
                p.iter().all(|v| v[i] > bare.centre[i] + bare.half[i])
                    || p.iter().all(|v| v[i] < bare.centre[i] - bare.half[i])
            }) {
                return false;
            }
            // Whether a function keeps the wanted sign in the box. A corner value of zero
            // lies outside.
            let keeps = |k: usize| {
                if values
                    .iter()
                    .all(|v| if bare.empty { v[k] >= 0.0 } else { v[k] < 0.0 })
                {
                    return true;
                }
                let middle = values[0][k] + dot(slopes[k], sub(bare.centre, p[0]));
                let spread = (0..3)
                    .map(|i| slopes[k][i].abs() * bare.half[i])
                    .sum::<f64>();
                if bare.empty {
                    middle > spread
                } else {
                    middle < -spread
                }
            };
            // A point on the other side, within the distance of the whole box, is as good: a
            // corner, or where an edge has both functions alike, which is where the greater
            // of the two is least.
            let witness = || {
                let alike =
                    (0..4)
                        .flat_map(|i| (0..i).map(move |j| (i, j)))
                        .filter_map(|(i, j)| {
                            let [a, b] = [i, j].map(|i| values[i][0] - values[i][1]);
                            ((a < 0.0) != (b < 0.0))
                                .then(|| add(p[i], mul(sub(p[j], p[i]), a / (a - b))))
                        });
                p.into_iter().chain(alike).any(|v| {
                    let far = (0..3)
                        .map(|i| ((v[i] - bare.centre[i]).abs() + bare.half[i]).powi(2))
                        .sum::<f64>()
                        .sqrt();
                    let pattern = self.pattern_value(v);
                    // On an aligned face there is material as far as the other surfaces say.
                    far <= self.distance
                        && if bare.empty {
                            let region = &self.region;
                            region.curved.value(&region.atoms, pattern, v) < 0.0
                        } else {
                            self.region.value(pattern, v) >= 0.0
                        }
                })
            };
            // Where one mean of the two functions is nowhere negative, they never both are.
            let mixed = || {
                let (mut from, mut to) = (0.0f64, 1.0f64);
                for [a, b] in values {
                    // `t a + (1 - t) b >= 0`
                    if a >= b {
                        if a < 0.0 {
                            return false;
                        }
                        if b < 0.0 {
                            from = from.max(-b / (a - b));
                        }
                    } else {
                        if b < 0.0 {
                            return false;
                        }
                        if a < 0.0 {
                            to = to.min(b / (b - a));
                        }
                    }
                }
                from <= to
            };
            let clear = if bare.empty {
                keeps(0) || keeps(1) || mixed()
            } else {
                keeps(0) && keeps(1)
            };
            !clear && !witness()
        })
    }

    fn settled(&self, centre: V, half: V, ask: Ask) -> Shown {
        let error = match ask {
            Ask::Reach { error, .. } => error,
            Ask::Feather | Ask::Thin => self.limit,
        };
        let radius = length(half);
        let here = radius * self.slope + error;
        let within = here + self.distance * self.slope;
        // The aligned faces near the box, and what the body is between them.
        let mut faces: Vec<(usize, i32, f64)> = Vec::new();
        let mut from: Slab = [0; 3];
        let mut to: Slab = [0; 3];
        for i in 0..3 {
            let axis = &self.grid.axes[i];
            let reach = half[i] + self.distance;
            from[i] = axis
                .faces
                .partition_point(|&line| axis.at(line) < centre[i] - reach);
            to[i] = axis
                .faces
                .partition_point(|&line| axis.at(line) <= centre[i] + reach);
            for &line in &axis.faces[from[i]..to[i]] {
                faces.push((i, line, axis.at(line)));
            }
        }
        let pattern = self.pattern_value(centre);
        let mut atoms: Vec<Atom<'_>> = self.region.atoms.iter().map(|p| p.atom.clone()).collect();
        let own = atoms.len();
        {
            match &self.pattern {
                Pattern::Lattice(beams) => beams.near(centre, within, &mut atoms),
                Pattern::Gyroid(gyroid) => {
                    if pattern.abs() <= within {
                        atoms.push(Atom {
                            shape: Shape::Wave(gyroid),
                            sign: 1.0,
                        });
                    }
                }
            }
            // A beam missing from the list may still hold the box.
            if pattern < -within {
                atoms.truncate(own);
            }
        }
        let local = Local {
            values: atoms.iter().map(|a| a.value(centre)).collect(),
            atoms,
            own,
            region: &self.region,
            pattern,
            within,
            here,
            centre,
        };
        let Some(curved) = local.node(&self.region.curved) else {
            return Shown::Nothing;
        };
        let open = matches!(curved, Near::Open { .. });
        let material = |slab: Slab| {
            self.region.reduced(slab) == Tree::Curved && !matches!(curved, Near::Decided(false))
        };
        let mut any = false;
        let mut senses: Vec<Face> = Vec::new();
        let mut signs: HashMap<(usize, i32), f64> = HashMap::new();
        for x in from[0]..=to[0] {
            for y in from[1]..=to[1] {
                for z in from[2]..=to[2] {
                    let slab = [x, y, z];
                    let here = material(slab);
                    any |= here;
                    for i in 0..3 {
                        if slab[i] == to[i] {
                            continue;
                        }
                        let mut next = slab;
                        next[i] += 1;
                        if here == material(next) {
                            continue;
                        }
                        let sense = if here { 1.0 } else { -1.0 };
                        let line = self.grid.axes[i].faces[slab[i]];
                        // Material on both sides in turn has no common way out.
                        if *signs.entry((i, line)).or_insert(sense) * sense < 0.0 {
                            return Shown::Nothing;
                        }
                    }
                }
            }
        }
        for &(axis, line, at) in &faces {
            if let Some(&sense) = signs.get(&(axis, line)) {
                senses.push(Face { axis, at, sense });
            }
        }
        if !any || senses.is_empty() && !open {
            return Shown::Both;
        }
        // A box the surface is not in only has to reach it, and not to pass it.
        let value = self.region.value(pattern, centre);
        let clear = value.abs() > radius * self.slope;
        if value.abs() > here {
            return Shown::Both;
        }
        let error = if clear {
            error.min(value.abs() + radius * self.slope)
        } else {
            error
        };
        let none = vec![vec![]];
        let (inward, outward, enter, leave) = match &curved {
            Near::Open {
                inward,
                outward,
                enter,
                leave,
            } if open => (inward, outward, enter, leave),
            _ => (&none, &none, &none, &none),
        };
        if let Ask::Feather = ask {
            return self.feather_at(&local, &senses, [inward, outward], radius);
        }
        // What each function may be off by. Where one surface of the body is alone, it is
        // interpolated on cells no larger than the grid's.
        let cell = self.spacing * 0.75f64.sqrt() * 1.5;
        let alone = local.values[..own]
            .iter()
            .filter(|v| v.abs() <= within + 2.0 * cell * self.slope)
            .count()
            == 1;
        let errors: Vec<f64> = local
            .atoms
            .iter()
            .enumerate()
            .map(|(i, atom)| {
                if i < own && alone {
                    let bend = atom.bend(centre, radius + cell) * cell * cell * 0.5;
                    error.min(MOVED * error + bend)
                } else {
                    error
                }
            })
            .collect();
        // A step from any point of the box that makes all functions of a case pass zero by
        // the error, inwards without leaving through an aligned face. A function the surface
        // is on may fall or rise by the error instead.
        let moves = |case: &[usize], sign: f64, on: bool| {
            let near = |i: usize| radius * self.slope + errors[i];
            let faces = if sign < 0.0 { &senses[..] } else { &[] };
            let beyond = |face: &Face| (centre[face.axis] - face.at) * face.sense;
            // All functions gain, or else those with room for the step are left out.
            // Of the aligned faces, those the step has to turn from are all, the ones near or
            // the ones that meet the box.
            let from = [f64::INFINITY, 0.3 * self.distance, 1e-9];
            from.into_iter().any(|from| {
                let all = from == f64::INFINITY;
                let mut wanted: Vec<(V, f64)> = case
                    .iter()
                    .filter(|&&i| all || local.values[i] * sign < near(i))
                    .map(|&i| (mul(local.atoms[i].gradient(centre), sign), 1.0))
                    .collect();
                // An aligned face is exact, so it only must not be crossed.
                let at_face = |face: &Face| beyond(face) + half[face.axis] >= -from;
                wanted.extend(
                    faces
                        .iter()
                        .filter(|face| at_face(face))
                        .map(|&face| (mul(face.normal(), sign), 1e-3)),
                );
                let v = match shortest(&wanted) {
                    Some(v) if length(v) > 0.0 => mul(v, 1.0 / length(v)),
                    None if wanted.is_empty() => [0.0; 3],
                    _ => return false,
                };
                [1.0, 0.7, 0.5, 0.35, 0.25, 0.12].into_iter().any(|share| {
                    let step = self.distance * share;
                    let end = add(centre, mul(v, step));
                    faces.iter().all(|face| {
                        let along = v[face.axis] * face.sense;
                        if at_face(face) {
                            along < 0.0
                        } else {
                            beyond(face) + half[face.axis] + along * step <= 0.0
                        }
                    }) && case.iter().all(|&i| {
                        let atom = &local.atoms[i];
                        let value = atom.value(end) * sign;
                        // From another point of the box the gain differs by at most the change
                        // of slope along the step.
                        value >= near(i)
                            || on
                                && value - local.values[i] * sign
                                    >= errors[i] + atom.bend(centre, radius + step) * step * radius
                    })
                })
            })
        };
        let into = inward.iter().all(|case| moves(case, -1.0, true))
            || enter.iter().any(|case| moves(case, -1.0, false));
        let out = outward
            .iter()
            .all(|case| case.is_empty() || moves(case, 1.0, true))
            || leave.iter().any(|case| moves(case, 1.0, false));
        let Ask::Reach { depth, rough, .. } = ask else {
            // One point on a side, within the distance of the whole box. The surface is only
            // missed where it is, and there the side has to be thin.
            let there = |cases: &Cases, sign: f64| {
                cases
                    .iter()
                    .any(|case| self.touches(&local, &senses, case, sign, radius))
            };
            let thin = |cases: &Cases, sign: f64| {
                clear
                    || cases
                        .iter()
                        .all(|case| self.shallow(&local, &senses, case, sign, radius, self.thin))
            };
            let into = into || there(enter, -1.0) && thin(inward, -1.0);
            let out = out || there(leave, 1.0) && thin(outward, 1.0);
            return if into && out {
                Shown::Both
            } else {
                Shown::Nothing
            };
        };
        if into && out {
            Shown::Both
        } else if !clear {
            Shown::Nothing
        } else if depth > rough {
            Shown::Beside
        } else if value > 0.0 {
            Shown::Empty
        } else {
            Shown::Full
        }
    }

    /// Whether there is no material, or no gap, but a feather within the distance.
    fn feather_at(
        &self,
        local: &Local<'_, '_>,
        senses: &[Face],
        [inward, outward]: [&Cases; 2],
        radius: f64,
    ) -> Shown {
        let shallow = |cases: &Cases, sign: f64| {
            cases
                .iter()
                .all(|case| self.shallow(local, senses, case, sign, radius, self.feather))
        };
        if shallow(inward, -1.0) {
            Shown::Empty
        } else if shallow(outward, 1.0) {
            Shown::Full
        } else {
            Shown::Nothing
        }
    }

    /// Whether the side where all functions of a case have one sign is nowhere deeper than
    /// `depth` within the distance of a box. The largest of the functions is no less than a
    /// weighted mean.
    fn shallow(
        &self,
        local: &Local<'_, '_>,
        senses: &[Face],
        case: &[usize],
        sign: f64,
        radius: f64,
        depth: f64,
    ) -> bool {
        let centre = local.centre;
        let ball = radius + self.distance;
        let faces = if sign < 0.0 { senses } else { &[] };
        let mut wanted: Vec<(V, f64)> = case
            .iter()
            .map(|&i| (mul(local.atoms[i].gradient(centre), sign), 1.0))
            .collect();
        wanted.extend(faces.iter().map(|&face| (mul(face.normal(), sign), 1.0)));
        let weights = balance(&wanted);
        let total: f64 = weights.iter().sum();
        if !(total > 0.0 && total.is_finite()) {
            return false;
        }
        let (mut slope, mut value) = ([0.0; 3], 0.0);
        for (&i, weight) in case.iter().zip(&weights) {
            let atom = &local.atoms[i];
            slope = add(slope, mul(atom.gradient(centre), weight / total));
            let sag = atom.bend(centre, ball) * ball * ball * 0.5;
            value += weight / total * (local.values[i] * -sign - sag);
        }
        for (face, weight) in faces.iter().zip(&weights[case.len()..]) {
            slope = add(slope, mul(face.normal(), weight / total));
            value += weight / total * (centre[face.axis] - face.at) * face.sense * -sign;
        }
        value - length(slope) * ball >= -depth
    }

    /// Whether one point within the distance of every point of a box is on the side where
    /// all functions of a case have one sign.
    fn touches(
        &self,
        local: &Local<'_, '_>,
        senses: &[Face],
        case: &[usize],
        sign: f64,
        radius: f64,
    ) -> bool {
        let centre = local.centre;
        let faces = if sign < 0.0 { senses } else { &[] };
        let there = |p: V| {
            faces
                .iter()
                .all(|face| (p[face.axis] - face.at) * face.sense <= -1e-9)
                && case.iter().all(|&i| local.atoms[i].value(p) * sign >= 1e-6)
        };
        if there(centre) {
            return true;
        }
        let reach = self.distance - radius;
        // From where a function keeps its sign it is left out, unless it is this near.
        [0.0, 0.1, 0.4, f64::INFINITY].into_iter().any(|share| {
            let near = share * self.distance;
            let mut wanted: Vec<(V, f64)> = case
                .iter()
                .filter(|&&i| local.values[i] * sign <= near)
                .map(|&i| (mul(local.atoms[i].gradient(centre), sign), 1.0))
                .collect();
            wanted.extend(
                faces
                    .iter()
                    .filter(|face| (centre[face.axis] - face.at) * face.sense >= -near)
                    .map(|&face| (mul(face.normal(), sign), 0.1)),
            );
            let Some(v) = shortest(&wanted).filter(|&v| length(v) > 0.0) else {
                return false;
            };
            (1..=8).any(|k| there(add(centre, mul(v, reach * f64::from(k) / 8.0 / length(v)))))
        })
    }
}
