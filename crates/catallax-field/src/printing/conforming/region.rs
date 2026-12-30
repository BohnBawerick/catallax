//! The body as a tree of minima and maxima over its surfaces, split by the faces that lie
//! on grid lines.
use super::*;
use catallax_numbers::Real;

/// The one leaf that repeats.
#[derive(Clone, Copy)]
pub(super) enum Repeat<'a> {
    Lattice(&'a Lattice),
    Gyroid(&'a Gyroid),
}

pub(super) fn pattern(plan: &Plan) -> Option<(usize, Repeat<'_>)> {
    let mut found = None;
    for (index, leaf) in plan.leaves.iter().enumerate() {
        if plan.leaf_registers[index].is_none() {
            continue;
        }
        let pattern = match leaf {
            geometry::Leaf::Lattice(lattice) => Repeat::Lattice(lattice),
            geometry::Leaf::Gyroid(gyroid) if !gyroid.graded() => Repeat::Gyroid(gyroid),
            geometry::Leaf::Gyroid(_) => return None,
            _ => continue,
        };
        if found.replace((index, pattern)).is_some() {
            return None;
        }
    }
    found
}

/// A minimum is a union and a maximum an intersection; values are negative inside.
#[derive(Clone, PartialEq, Debug)]
pub(super) enum Node {
    Decided(bool),
    Atom(usize),
    Pattern,
    Least(Vec<Node>),
    Most(Vec<Node>),
}

/// What is left of the body between aligned faces.
#[derive(Clone, Copy, PartialEq, Eq, Hash, Debug)]
pub(super) enum Tree {
    Outside,
    Curved,
}

/// How many aligned faces of each axis lie below a cell.
pub(super) type Slab = [usize; 3];

pub(super) struct Part<'a> {
    pub atom: Atom<'a>,
    /// The axis plane this is, in the grid's frame: the axis and its position.
    pub plane: Option<(usize, f64)>,
    /// Whether a grid line lies on it.
    pub aligned: bool,
}

/// Surfaces that a body lies inside.
#[derive(Default)]
pub(super) struct Ends {
    /// Each by its way out and its offset along it.
    pub planes: Vec<(V, f64)>,
    /// Each by a point of the axis, its direction and the radius.
    pub rounds: Vec<(V, V, f64)>,
}

pub(super) struct Region<'a> {
    pub atoms: Vec<Part<'a>>,
    root: Node,
    /// The one undecided remainder shared by all slabs that have one.
    pub curved: Node,
    /// The remainder without the pattern it is met with, if there is more to it.
    pub rest: Option<Node>,
    slabs: Vec<Tree>,
    shape: Slab,
    /// World from grid.
    turn: [V; 3],
    shift: V,
    pub mirrored: bool,
}

impl Node {
    pub(super) fn value(&self, atoms: &[Part<'_>], pattern: f64, p: V) -> f64 {
        match self {
            Self::Decided(inside) => {
                if *inside {
                    f64::NEG_INFINITY
                } else {
                    f64::INFINITY
                }
            }
            Self::Atom(i) => atoms[*i].atom.value(p),
            Self::Pattern => pattern,
            Self::Least(parts) => parts
                .iter()
                .map(|n| n.value(atoms, pattern, p))
                .fold(f64::INFINITY, f64::min),
            Self::Most(parts) => parts
                .iter()
                .map(|n| n.value(atoms, pattern, p))
                .fold(f64::NEG_INFINITY, f64::max),
        }
    }
    /// Collects the atoms that can decide the value within `margin` of a point's value,
    /// and reports whether the pattern can.
    pub(super) fn deciding(
        &self,
        atoms: &[Part<'_>],
        pattern: f64,
        p: V,
        margin: f64,
        out: &mut Vec<usize>,
    ) -> bool {
        match self {
            Self::Decided(_) => false,
            Self::Atom(i) => {
                if !out.contains(i) {
                    out.push(*i);
                }
                false
            }
            Self::Pattern => true,
            Self::Least(parts) | Self::Most(parts) => {
                let own = self.value(atoms, pattern, p);
                let mut any = false;
                for part in parts {
                    if (part.value(atoms, pattern, p) - own).abs() <= margin {
                        any |= part.deciding(atoms, pattern, p, margin, out);
                    }
                }
                any
            }
        }
    }
    fn reduce(&self, decide: &impl Fn(usize) -> Option<bool>) -> Self {
        let join = |parts: &[Node], absorbing: bool| {
            let mut kept: Vec<Node> = Vec::new();
            for part in parts {
                match part.reduce(decide) {
                    Self::Decided(inside) if inside == absorbing => {
                        return Err(Self::Decided(absorbing));
                    }
                    Self::Decided(_) => (),
                    Self::Least(inner) if absorbing => kept.extend(inner),
                    Self::Most(inner) if !absorbing => kept.extend(inner),
                    part if kept.contains(&part) => (),
                    part => kept.push(part),
                }
            }
            match kept.len() {
                0 => Err(Self::Decided(!absorbing)),
                1 => Err(kept.pop().expect("one part")),
                _ => Ok(kept),
            }
        };
        match self {
            Self::Atom(i) => decide(*i).map_or(Self::Atom(*i), Self::Decided),
            Self::Least(parts) => join(parts, true).map_or_else(|n| n, Self::Least),
            Self::Most(parts) => join(parts, false).map_or_else(|n| n, Self::Most),
            other => other.clone(),
        }
    }
}

/// The frame of the grid as its rotation and origin: world = turn · grid + shift.
fn frame(pattern: Repeat<'_>) -> ([V; 3], V) {
    match pattern {
        Repeat::Lattice(lattice) => lattice.fast_frame(),
        Repeat::Gyroid(_) => (
            [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
            [0.0; 3],
        ),
    }
}

impl<'a> Region<'a> {
    pub(super) fn new(
        plan: &'a Plan,
        (leaf, pattern): (usize, Repeat<'a>),
        dec: &mut Decider,
    ) -> Result<Option<Self>, Refusal> {
        let (turn, shift) = frame(pattern);
        let mut atoms = Vec::new();
        let mut nodes: Vec<Option<Node>> = vec![None; plan.leaves.len()];
        for (index, definition) in plan.leaves.iter().enumerate() {
            if plan.leaf_registers[index].is_none() {
                continue;
            }
            if index == leaf {
                nodes[index] = Some(Node::Pattern);
                continue;
            }
            let Some(surfaces) = supports(definition, dec)? else {
                return Ok(None);
            };
            let mut parts = Vec::with_capacity(surfaces.len());
            for surface in &surfaces {
                let Some(part) = part(surface, &turn, shift, dec)? else {
                    return Ok(None);
                };
                parts.push(Node::Atom(atoms.len()));
                atoms.push(part);
            }
            nodes[index] = Some(Node::Most(parts));
        }
        let Some(root) = expand(plan, plan.root, false, &nodes, &mut atoms) else {
            return Ok(None);
        };
        // Only a filled region: the pattern met with a body of its own.
        let root = root.reduce(&|_| None);
        if !matches!(&root, Node::Most(parts) if parts.contains(&Node::Pattern)) {
            return Ok(None);
        }
        let determinant = dot(cross(turn[0], turn[1]), turn[2]);
        Ok(Some(Self {
            atoms,
            curved: root.clone(),
            rest: None,
            root,
            slabs: Vec::new(),
            shape: [1; 3],
            turn,
            shift,
            mirrored: determinant < 0.0,
        }))
    }

    /// The farthest that a face parallel to the grid lies from a grid line.
    pub(super) fn missed(&self, spacing: f64) -> f64 {
        self.atoms
            .iter()
            .filter_map(|part| part.plane)
            .map(|(_, x)| (x - (x / spacing).round() * spacing).abs())
            .fold(0.0, f64::max)
    }

    /// Lays the grid lines and moves the nearest one onto each face parallel to them that
    /// is within `shift` of it. `None` if there would be too many.
    pub(super) fn axes(
        &mut self,
        world: &[[Rational; 2]; 3],
        spacing: f64,
        shift: f64,
    ) -> Option<[Axis; 3]> {
        let world = world
            .each_ref()
            .map(|b| b.each_ref().map(Rational::to_f64_nearest));
        let mut bounds = [[f64::INFINITY, f64::NEG_INFINITY]; 3];
        for bits in 0..8usize {
            let corner: V = std::array::from_fn(|i| world[i][bits >> i & 1]);
            let q = sub(corner, self.shift);
            for (i, bound) in bounds.iter_mut().enumerate() {
                let x = (0..3).map(|j| self.turn[j][i] * q[j]).sum::<f64>();
                *bound = [bound[0].min(x), bound[1].max(x)];
            }
        }
        let limit = f64::from(1 << 13);
        if bounds
            .iter()
            .flatten()
            .any(|x| (x / spacing).abs().partial_cmp(&limit) != Some(std::cmp::Ordering::Less))
        {
            return None;
        }
        let mut axes = bounds.map(|[lo, hi]| {
            let first = (lo / spacing).floor() as i32 - 2;
            let last = (hi / spacing).ceil() as i32 + 2;
            Axis {
                first,
                lines: (first..=last).map(|j| f64::from(j) * spacing).collect(),
                faces: Vec::new(),
            }
        });
        for part in &mut self.atoms {
            let Some((i, x)) = part.plane else { continue };
            let axis = &mut axes[i];
            let line = (x / spacing).round();
            // Planes beyond the bounds never meet the body.
            if !(line > f64::from(axis.first)
                && line < f64::from(axis.first) + axis.lines.len() as f64 - 1.0)
            {
                continue;
            }
            if (x - line * spacing).abs() > shift {
                continue;
            }
            let line = line as i32;
            let at = (line - axis.first) as usize;
            match axis.faces.binary_search(&line) {
                Ok(_) => part.aligned = axis.lines[at].total_cmp(&x).is_eq(),
                Err(place) => {
                    if x - axis.lines[at - 1] > spacing * 0.25
                        && axis.lines[at + 1] - x > spacing * 0.25
                    {
                        axis.lines[at] = x;
                        axis.faces.insert(place, line);
                        part.aligned = true;
                    }
                }
            }
        }
        if !self.divide(&axes) {
            for part in &mut self.atoms {
                part.aligned = false;
            }
            for axis in &mut axes {
                axis.faces.clear();
            }
            self.curved = self.root.clone();
            self.slabs = vec![Tree::Curved];
            self.shape = [1; 3];
        }
        self.rest = match &self.curved {
            Node::Most(parts) => {
                let mut rest: Vec<Node> = parts
                    .iter()
                    .filter(|&part| *part != Node::Pattern)
                    .cloned()
                    .collect();
                Some(if rest.len() == 1 {
                    rest.remove(0)
                } else {
                    Node::Most(rest)
                })
            }
            _ => None,
        };
        Some(axes)
    }

    /// Reduces the body in every slab. False when two slabs keep different remainders,
    /// which no single interpolated function describes.
    fn divide(&mut self, axes: &[Axis; 3]) -> bool {
        self.shape = std::array::from_fn(|i| axes[i].faces.len() + 1);
        self.slabs.clear();
        let mut curved: Option<Node> = None;
        for z in 0..self.shape[2] {
            for y in 0..self.shape[1] {
                for x in 0..self.shape[0] {
                    let slab = [x, y, z];
                    let node = self.root.reduce(&|i| {
                        let part = &self.atoms[i];
                        let (axis, at) = part.plane.filter(|_| part.aligned)?;
                        let below =
                            slab[axis] == 0 || axes[axis].at(axes[axis].faces[slab[axis] - 1]) < at;
                        let Shape::Plane { normal, .. } = part.atom.shape else {
                            return None;
                        };
                        // Negative values are inside.
                        Some((normal[axis] * part.atom.sign > 0.0) == below)
                    });
                    self.slabs.push(match node {
                        Node::Decided(_) => Tree::Outside,
                        node => {
                            if curved.as_ref().is_some_and(|c| *c != node) {
                                return false;
                            }
                            curved = Some(node);
                            Tree::Curved
                        }
                    });
                }
            }
        }
        self.curved = curved.unwrap_or(Node::Decided(false));
        true
    }

    pub(super) fn value(&self, pattern: f64, p: V) -> f64 {
        self.root.value(&self.atoms, pattern, p)
    }

    /// The surfaces the whole body lies inside.
    pub(super) fn ends(&self) -> Ends {
        let mut pending = vec![&self.root];
        let mut ends = Ends::default();
        while let Some(node) = pending.pop() {
            match node {
                Node::Most(parts) => pending.extend(parts),
                Node::Atom(i) => {
                    let atom = &self.atoms[*i].atom;
                    match atom.shape {
                        Shape::Plane { normal, offset } => {
                            ends.planes
                                .push((mul(normal, atom.sign), offset * atom.sign));
                        }
                        Shape::Line {
                            point,
                            along,
                            radius,
                        } if atom.sign > 0.0 => ends.rounds.push((point, along, radius)),
                        _ => (),
                    }
                }
                _ => (),
            }
        }
        ends
    }

    pub(super) fn reduced(&self, slab: Slab) -> Tree {
        self.slabs[slab[0] + self.shape[0] * (slab[1] + self.shape[1] * slab[2])]
    }
    pub(super) fn place(&self, p: V) -> V {
        std::array::from_fn(|i| dot(self.turn[i], p) + self.shift[i])
    }
}

/// The body's Boolean tree, with complements pushed down to the surfaces.
fn expand<'a>(
    plan: &Plan,
    register: usize,
    complement: bool,
    leaves: &[Option<Node>],
    atoms: &mut Vec<Part<'a>>,
) -> Option<Node> {
    Some(match plan.instructions[register] {
        Instruction::Empty => Node::Decided(complement),
        Instruction::Leaf(i) => {
            let node = leaves[i].as_ref()?;
            match node {
                node if !complement => node.clone(),
                Node::Most(parts) => Node::Least(
                    parts
                        .iter()
                        .map(|part| {
                            let Node::Atom(i) = part else { return None };
                            let mut part = Part {
                                atom: atoms[*i].atom.clone(),
                                plane: atoms[*i].plane,
                                aligned: false,
                            };
                            part.atom.sign = -part.atom.sign;
                            atoms.push(part);
                            Some(Node::Atom(atoms.len() - 1))
                        })
                        .collect::<Option<_>>()?,
                ),
                // Only a filled region is interpolated.
                _ => return None,
            }
        }
        Instruction::Boolean { kind, a, b } => {
            let other = complement != (kind == BooleanKind::Subtract);
            let parts = vec![
                expand(plan, a, complement, leaves, atoms)?,
                expand(plan, b, other, leaves, atoms)?,
            ];
            if (kind == BooleanKind::Union) != complement {
                Node::Least(parts)
            } else {
                Node::Most(parts)
            }
        }
    })
}

/// The surfaces a leaf is the intersection of, with their inner sides negative.
fn supports(leaf: &geometry::Leaf, dec: &mut Decider) -> Result<Option<Vec<Surface>>, Refusal> {
    Ok(match leaf {
        geometry::Leaf::Primitive(_) | geometry::Leaf::Cell(_) => Some(
            leaf.constraints()
                .iter()
                .map(|c| c.surface().clone())
                .collect(),
        ),
        geometry::Leaf::Feature(feature) => feature.convex_supports(dec)?,
        _ => None,
    })
}

fn number(x: &Real, dec: &mut Decider) -> Result<f64, Refusal> {
    Ok(match x.rational_ref() {
        Some(x) => x.to_f64_nearest(),
        None => geometry::enclose(x, 192, dec)?.to_interval().mid(),
    })
}
fn turned(turn: &[V; 3], v: V) -> V {
    std::array::from_fn(|i| (0..3).map(|j| turn[j][i] * v[j]).sum::<f64>())
}

/// A surface in the grid's frame.
fn part<'a>(
    surface: &Surface,
    turn: &[V; 3],
    shift: V,
    dec: &mut Decider,
) -> Result<Option<Part<'a>>, Refusal> {
    let mut unit = |v: &catallax_shapes::Vector3| -> Result<V, Refusal> {
        let v = [number(&v.x, dec)?, number(&v.y, dec)?, number(&v.z, dec)?];
        let v = turned(turn, v);
        Ok(mul(v, 1.0 / length(v)))
    };
    let direction = match surface {
        Surface::Plane(s) => unit(&s.normal)?,
        Surface::Cylinder(s) => unit(&s.axis)?,
        Surface::Sphere(s) => unit(&s.axis)?,
        Surface::Cone(s) => unit(&s.axis)?,
        Surface::Torus(s) => unit(&s.axis)?,
        _ => return Ok(None),
    };
    let mut point = |p: &catallax_shapes::Point3| -> Result<V, Refusal> {
        let p = [number(&p.x, dec)?, number(&p.y, dec)?, number(&p.z, dec)?];
        Ok(turned(turn, sub(p, shift)))
    };
    let mut plane = None;
    let shape = match surface {
        Surface::Plane(s) => {
            let normal = direction;
            let origin = point(&s.origin)?;
            if let Some(axis) = (0..3).find(|&i| normal[i].abs().total_cmp(&1.0).is_eq()) {
                plane = Some((axis, origin[axis]));
            }
            Shape::Plane {
                normal,
                offset: dot(normal, origin),
            }
        }
        Surface::Cylinder(s) => Shape::Line {
            point: point(&s.origin)?,
            along: direction,
            radius: number(&s.radius_sq, dec)?.sqrt(),
        },
        Surface::Sphere(s) => Shape::Ball {
            centre: point(&s.center)?,
            radius: number(&s.radius, dec)?,
        },
        Surface::Cone(s) => {
            let apex = point(&s.apex)?;
            let slope = number(&s.slope, dec)?;
            let secant = (1.0 + slope * slope).sqrt();
            Shape::Cone {
                apex,
                along: direction,
                sine: slope / secant,
                cosine: 1.0 / secant,
            }
        }
        Surface::Torus(s) => Shape::Ring {
            centre: point(&s.center)?,
            along: direction,
            major: number(&s.major, dec)?,
            minor: number(&s.minor, dec)?,
        },
        _ => return Ok(None),
    };
    Ok(Some(Part {
        atom: Atom { shape, sign: 1.0 },
        plane,
        aligned: false,
    }))
}
