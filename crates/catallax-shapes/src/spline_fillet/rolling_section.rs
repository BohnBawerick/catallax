//! Certified level sets of a plane on the procedural arc, not its fitted skin.
//! A leaf is a Taylor enclosure in station and a quadratic Bernstein polynomial
//! in sector. A strict partial and a complete count on all four sides determine
//! the whole zero set, including components with no hits on the strip boundary.
use super::*;
use crate::Plane;
use catallax_numbers::Real;
#[path = "rolling_partition.rs"]
mod partition;
pub use partition::RollingPlaneRelation;

type Range = [Rational; 2];
type Domain = [Range; 2];
type Row = [Ball; 3];

fn unresolved(why: &str) -> Refusal {
    Refusal::new(SPLINE_FILLET_CUT, why)
}

/// Isolation of one ordered root on a constant-parameter line. Coordinate
/// zero is station, one is sector. The varying coordinate is strictly inside
/// `bracket` and the defining plane equation crosses zero exactly once there.
#[derive(Clone, Debug)]
pub struct RollingPlaneRoot {
    /// Fixed coordinate index.
    pub fixed: usize,
    /// Exact value of the fixed coordinate.
    pub at: Rational,
    /// Certified isolation interval in the other coordinate.
    pub bracket: Range,
    /// Sign of the plane residual's derivative along the varying coordinate.
    pub increasing: bool,
}

/// One regular graph cell. The positive halfspace is on the right in the
/// (station, sector) orientation.
#[derive(Debug)]
pub struct RollingPlanePiece {
    /// Certified closed parameter rectangle.
    pub domain: Domain,
    /// Entry and exit on its sides, in traversal order.
    pub ends: [RollingPlaneRoot; 2],
    /// Index of a coordinate in which the equation is strictly monotone.
    pub dependent: usize,
    /// Direction of travel in the complementary, free coordinate.
    pub free_increasing: bool,
    /// Relation to each clipping plane in the requested order.
    pub relations: Vec<RollingPlaneRelation>,
}

/// Maximal connected component on the finite band, before physical trimming.
#[derive(Debug)]
pub struct RollingPlaneBranch {
    /// Directed graph cells with shared, uniquely identified border roots.
    pub pieces: Vec<RollingPlanePiece>,
    /// The last cell continues into the first one without touching the border.
    pub closed: bool,
}

// Each extension at a seam is based at the same left endpoint. Hull their
// Taylor models, not derivatives taken across a merely C1 contact seam.
#[derive(Debug)]
pub(super) struct Sector([[[Ball; 4]; 3]; 3]);
impl Sector {
    pub(super) fn new(start: &[[Jet; 4]; 3], span: &[[Jet; 4]; 3]) -> Self {
        Self(std::array::from_fn(|j| {
            std::array::from_fn(|order| {
                std::array::from_fn(|k| {
                    if order == 2 {
                        span[j][k].0[2].clone()
                    } else {
                        start[j][k].0[order].clone()
                    }
                })
            })
        }))
    }
    pub(super) fn hull(&self, other: &Self) -> Self {
        Self(std::array::from_fn(|i| {
            std::array::from_fn(|j| {
                std::array::from_fn(|k| self.0[i][j][k].hull(&other.0[i][j][k]))
            })
        }))
    }
    fn project(&self, n: &[Ball; 4]) -> [Row; 3] {
        std::array::from_fn(|i| {
            std::array::from_fn(|j| {
                (0..4).fold(ball(&Rational::zero()), |v, k| v + &n[k] * &self.0[i][j][k])
            })
        })
    }
}

fn sign(x: &Ball) -> Option<bool> {
    (!x.contains_zero()).then(|| x.lo().sign() == Sign::Positive)
}
fn strict(row: &Row) -> Option<bool> {
    sign(&row[0].hull(&row[1]).hull(&row[2]))
}
fn slope(row: &Row) -> Option<bool> {
    sign(&(&row[1] - &row[0]).hull(&(&row[2] - &row[1])))
}
fn unit() -> Range {
    [Rational::zero(), Rational::one()]
}
// Use a common asymmetric partition: symmetric roots often land exactly
// on a midpoint. The fixed ratio preserves nesting on both sides of a seam.
fn split(range: &Range) -> [Range; 2] {
    let mid = &range[0] + &((&range[1] - &range[0]) * Rational::from_i64(3)).mul_pow2(-3);
    [[range[0].clone(), mid.clone()], [mid, range[1].clone()]]
}
fn subdivide(net: &[Row; 3]) -> [[Row; 3]; 2] {
    let lambda = ball(&Rational::from_i64(3).mul_pow2(-3));
    let complement = ball(&Rational::from_i64(5).mul_pow2(-3));
    let mean = |a: &Row, b: &Row| -> Row {
        std::array::from_fn(|i| &a[i] * &complement + &b[i] * &lambda)
    };
    let ab = mean(&net[0], &net[1]);
    let bc = mean(&net[1], &net[2]);
    let middle = mean(&ab, &bc);
    [
        [net[0].clone(), ab, middle.clone()],
        [middle, bc, net[2].clone()],
    ]
}

struct Rectangle<'a> {
    base: &'a Rational,
    domain: Domain,
    net: [Row; 3],
}

enum Proof {
    Empty,
    Arc(Box<RollingPlanePiece>),
    Bisect(usize),
    Refine,
}
impl Rectangle<'_> {
    fn row(&self, dt: &Ball) -> Row {
        self.net
            .each_ref()
            .map(|[a, b, c]| a + &(dt * &(b + &(dt * c))))
    }
    fn decide(&self) -> Proof {
        let t = self.domain[0].each_ref().map(|x| ball(&(x - self.base)));
        let dt = t[0].hull(&t[1]);
        let all = self.row(&dt);
        if strict(&all).is_some() {
            return Proof::Empty;
        }
        let derivative = self.net.each_ref().map(|[_, b, c]| b + &(&dt * &(c + c)));
        let along = strict(&derivative);
        let across = slope(&all);
        let ends = t.each_ref().map(|x| self.row(x));
        let mut roots = [None, None];
        for fixed in 0..2 {
            for (side, edge) in ends.iter().enumerate() {
                let varying = 1 - fixed;
                let j = 2 * side;
                let (lo, hi, rising) = if fixed == 0 {
                    if strict(edge).is_some() {
                        continue;
                    }
                    (sign(&edge[0]), sign(&edge[2]), slope(edge))
                } else {
                    if sign(&all[j]).is_some() {
                        continue;
                    }
                    (sign(&ends[0][j]), sign(&ends[1][j]), sign(&derivative[j]))
                };
                let (Some(lo), Some(hi), Some(rising)) = (lo, hi, rising) else {
                    return Proof::Bisect(varying);
                };
                if lo == hi {
                    continue;
                }
                let exit = usize::from(rising == (side == fixed));
                if roots[exit].is_some() {
                    return Proof::Bisect(varying);
                }
                roots[exit] = Some(RollingPlaneRoot {
                    fixed,
                    at: self.domain[fixed][side].clone(),
                    bracket: self.domain[varying].clone(),
                    increasing: rising,
                });
            }
        }
        let dependent = if along.is_some() {
            0
        } else if across.is_some() {
            1
        } else {
            return Proof::Refine;
        };
        match roots {
            [None, None] => Proof::Empty,
            [Some(start), Some(end)] => Proof::Arc(Box::new(RollingPlanePiece {
                domain: self.domain.clone(),
                ends: [start, end],
                dependent,
                free_increasing: along.unwrap_or_else(|| !across.unwrap()),
                relations: Vec::new(),
            })),
            _ => Proof::Bisect(dependent),
        }
    }
    fn visit(
        self,
        depth: [usize; 2],
        out: &mut Vec<RollingPlanePiece>,
        dec: &mut Decider,
    ) -> Result<(), Refusal> {
        dec.charge_work(640)?;
        let axis = match self.decide() {
            Proof::Empty => return Ok(()),
            Proof::Arc(arc) => {
                out.push(*arc);
                return Ok(());
            }
            Proof::Bisect(axis) => axis,
            Proof::Refine => usize::from(depth[1] < depth[0]),
        };
        if depth[axis] >= 16 {
            return Err(unresolved(
                "plane contact, coincidence or border root is not isolated on the rolling band",
            ));
        }
        let mut next = depth;
        next[axis] += 1;
        let ranges = split(&self.domain[axis]);
        let nets = if axis == 1 {
            subdivide(&self.net)
        } else {
            [self.net.clone(), self.net]
        };
        for (range, net) in ranges.into_iter().zip(nets) {
            let mut domain = self.domain.clone();
            domain[axis] = range;
            Self {
                base: self.base,
                domain,
                net,
            }
            .visit(next, out, dec)?;
        }
        Ok(())
    }
}

// Children use a common split. At a station join the two sector partitions
// share [0,1]; at an internal sector line the station partitions share the
// parent leaf. Strictly overlapping brackets are nested, hence both isolate
// the same root. Touching endpoints alone never identify an event.
fn stitch(
    pieces: Vec<RollingPlanePiece>,
    domain: Domain,
    dec: &mut Decider,
) -> Result<Vec<RollingPlaneBranch>, Refusal> {
    let mut lines = BTreeMap::new();
    let mut next = vec![None; pieces.len()];
    let mut incoming = vec![false; pieces.len()];
    for (i, piece) in pieces.iter().enumerate() {
        for (end, r) in piece.ends.iter().enumerate() {
            if domain[r.fixed].contains(&r.at) {
                continue;
            }
            lines
                .entry((r.fixed, &r.at))
                .or_insert_with(Vec::new)
                .push((r, i, end));
        }
    }
    for mut hits in lines.into_values() {
        dec.charge_work(16 * hits.len() as u64)?;
        hits.sort_by_key(|hit| &hit.0.bracket);
        let (pairs, remainder) = hits.as_chunks::<2>();
        for pair in pairs {
            let (a, i, left) = pair[0];
            let (b, j, right) = pair[1];
            if left == right
                || a.increasing != b.increasing
                || !(a.bracket[0] <= b.bracket[0] && b.bracket[1] <= a.bracket[1]
                    || b.bracket[0] <= a.bracket[0] && a.bracket[1] <= b.bracket[1])
            {
                return Err(unresolved("a shared station has inconsistent plane roots"));
            }
            let (before, after) = if left == 1 { (i, j) } else { (j, i) };
            next[before] = Some(after);
            incoming[after] = true;
        }
        if !remainder.is_empty() {
            return Err(unresolved("unpaired interior plane root"));
        }
    }
    let mut pending: Vec<_> = pieces.into_iter().map(Some).collect();
    let mut branches = Vec::new();
    for closed in [false, true] {
        for (start, &has_in) in incoming.iter().enumerate() {
            if has_in != closed || pending[start].is_none() {
                continue;
            }
            let mut pieces = Vec::new();
            let mut at = start;
            loop {
                pieces.push(
                    pending[at]
                        .take()
                        .ok_or_else(|| unresolved("plane branch revisits another component"))?,
                );
                match next[at] {
                    Some(to) if to != start => at = to,
                    stop if stop.is_some() == closed => break,
                    _ => return Err(unresolved("open and cyclic plane branches meet")),
                }
            }
            branches.push(RollingPlaneBranch { pieces, closed });
        }
    }
    Ok(branches)
}

impl RollingCover {
    /// Cover every zero on the finite defining band. No edge seeds are needed.
    /// Coincidence or an unresolved critical point is not an empty section.
    pub fn plane_sections(
        &self,
        plane: &Plane,
        dec: &mut Decider,
    ) -> Result<Vec<RollingPlaneBranch>, Refusal> {
        self.partition_plane(plane, &[], dec)
    }

    /// In addition to the complete level set, isolate crossings with each
    /// supporting plane of the tool boundary, in the same parameter space.
    pub fn partition_plane(
        &self,
        plane: &Plane,
        clips: &[Plane],
        dec: &mut Decider,
    ) -> Result<Vec<RollingPlaneBranch>, Refusal> {
        let (Some(first), Some(last)) = (self.cells.first(), self.cells.last()) else {
            return Ok(Vec::new());
        };
        let equations = partition::Planes::new(plane, clips, dec)?;
        let mut arcs = Vec::new();
        for cell in &self.cells {
            let index = arcs.len();
            dec.charge_work(432)?;
            Rectangle {
                base: &cell.range[0],
                domain: [cell.range.clone(), unit()],
                net: cell.sector.project(equations.primary()),
            }
            .visit([0; 2], &mut arcs, dec)?;
            equations.partition(cell, &mut arcs[index..], dec)?;
        }
        let domain = [[first.range[0].clone(), last.range[1].clone()], unit()];
        stitch(arcs, domain, dec)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    // Lift x(t,w) into a unit-weight homogeneous graph and cut by x=0.
    // Coefficients are quadratic Bernstein in w and Taylor in t.
    fn section(rows: [[i64; 3]; 3]) -> Result<Vec<RollingPlaneBranch>, Refusal> {
        let zero = Rational::zero();
        let domain = [unit(), unit()];
        let mut pieces = Vec::new();
        let mut dec = Decider::default();
        Rectangle {
            base: &zero,
            domain: domain.clone(),
            net: rows.map(|r| r.map(|x| ball(&Rational::from_i64(x)))),
        }
        .visit([0; 2], &mut pieces, &mut dec)?;
        stitch(pieces, domain, &mut dec)
    }

    #[test]
    fn closed_component_with_no_boundary_hits() {
        // 32 ((t-1/2)^2 + (w-1/2)^2) - 3
        let branches = section([[13, -32, 32], [-3, -32, 32], [13, -32, 32]]).unwrap();
        let [ring] = branches.as_slice() else {
            panic!("expected one isolated oval")
        };
        assert!(ring.closed);
        assert!(
            ring.pieces
                .iter()
                .flat_map(|p| &p.ends)
                .all(|r| !unit().contains(&r.at))
        );
    }

    #[test]
    fn disjoint_open_components_survive_reversed_orientation() {
        // (4w-1)(4w-3) = 16w^2 - 16w + 3
        for orientation in [-1, 1] {
            let branches = section([3, -5, 3].map(|x| [orientation * x, 0, 0])).unwrap();
            let [first, second] = branches.as_slice() else {
                panic!("expected both disjoint lines")
            };
            assert!(!first.closed && !second.closed);
            let start = |branch: &RollingPlaneBranch| branch.pieces[0].ends[0].at.clone();
            assert_eq!(start(first), Rational::from_i64(i64::from(orientation < 0)));
            assert_ne!(start(first), start(second));
        }
    }

    #[test]
    fn tangency_and_coincidence_are_not_separation() {
        for net in [[[0; 3]; 3], [[1, 0, 0], [-1, 0, 0], [1, 0, 0]]] {
            assert_eq!(section(net).unwrap_err().code, SPLINE_FILLET_CUT);
        }
        // The same tangent parabola displaced by 2^-20 at its minimum.
        let apart = section([[1_048_577, 0, 0], [-1_048_575, 0, 0], [1_048_577, 0, 0]]).unwrap();
        assert!(apart.is_empty());
    }
}
