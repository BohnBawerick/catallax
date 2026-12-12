//! Face soups with curved faces: boxes, cylinders, spheres and tori written into
//! one shell. Faces are written as stated; the soup is not required to be a valid
//! solid, which is what the self-intersection tests need.
#![allow(dead_code)]

use std::collections::BTreeMap;

use catallax_numbers::Rational;

use super::{Writer, dec, r};

type P3 = [Rational; 3];

/// A ring hole: centre, axis index, reference index, radius, traversed forward.
pub type Hole = (P3, usize, usize, Rational, bool);

#[derive(Clone, Copy, PartialEq, Eq)]
pub enum Caps {
    Both,
    TopOnly,
    None,
}

pub struct Soup {
    w: Writer,
    faces: Vec<u64>,
    vertex: BTreeMap<P3, u64>,
    line: BTreeMap<(P3, P3), u64>,
    circle: BTreeMap<String, u64>,
}

impl Soup {
    pub fn new() -> Self {
        Self {
            w: Writer { lines: Vec::new() },
            faces: Vec::new(),
            vertex: BTreeMap::new(),
            line: BTreeMap::new(),
            circle: BTreeMap::new(),
        }
    }

    fn vertex(&mut self, p: &P3) -> u64 {
        if let Some(v) = self.vertex.get(p) {
            return *v;
        }
        let pt = self.w.point(p);
        let v = self.w.add(format!("VERTEX_POINT('',#{pt})"));
        self.vertex.insert(p.clone(), v);
        v
    }

    fn dir(&mut self, d: &P3) -> u64 {
        self.w.add(format!(
            "DIRECTION('',({},{},{}))",
            dec(&d[0]),
            dec(&d[1]),
            dec(&d[2])
        ))
    }

    fn placement(&mut self, origin: &P3, axis: &P3, reference: &P3) -> u64 {
        let o = self.w.point(origin);
        let (a, b) = (self.dir(axis), self.dir(reference));
        self.w.add(format!("AXIS2_PLACEMENT_3D('',#{o},#{a},#{b})"))
    }

    fn unit(axis: usize) -> P3 {
        std::array::from_fn(|i| if i == axis { r("1") } else { r("0") })
    }

    fn at(base: &P3, axis: usize, by: &Rational) -> P3 {
        let mut p = base.clone();
        p[axis] = &p[axis] + by;
        p
    }

    /// A straight shared edge and its orientation as used from `from` to `to`.
    fn segment(&mut self, from: &P3, to: &P3) -> (u64, bool) {
        let forward = from < to;
        let (lo, hi) = if forward { (from, to) } else { (to, from) };
        let key = (lo.clone(), hi.clone());
        if let Some(e) = self.line.get(&key) {
            return (*e, forward);
        }
        let (v0, v1) = (self.vertex(lo), self.vertex(hi));
        let d: P3 = std::array::from_fn(|i| &hi[i] - &lo[i]);
        let origin = self.w.point(lo);
        let dir = self.dir(&d);
        let vec = self.w.add(format!("VECTOR('',#{dir},1.0)"));
        let line = self.w.add(format!("LINE('',#{origin},#{vec})"));
        let e = self
            .w
            .add(format!("EDGE_CURVE('',#{v0},#{v1},#{line},.T.)"));
        self.line.insert(key, e);
        (e, forward)
    }

    /// A circle edge about `axis` through its first vertex at `centre + radius * unit(ref_axis)`.
    fn ring(&mut self, centre: &P3, axis: usize, ref_axis: usize, radius: &Rational) -> u64 {
        let key = format!("{centre:?}{axis}{radius:?}");
        if let Some(e) = self.circle.get(&key) {
            return *e;
        }
        let first = Self::at(centre, ref_axis, radius);
        let v = self.vertex(&first);
        let pl = self.placement(centre, &Self::unit(axis), &Self::unit(ref_axis));
        let c = self.w.add(format!("CIRCLE('',#{pl},{})", dec(radius)));
        let e = self.w.add(format!("EDGE_CURVE('',#{v},#{v},#{c},.T.)"));
        self.circle.insert(key, e);
        e
    }

    fn oriented(&mut self, edge: u64, forward: bool) -> u64 {
        self.w.add(format!(
            "ORIENTED_EDGE('',*,*,#{edge},.{}.)",
            if forward { "T" } else { "F" }
        ))
    }

    /// A bound of one loop.
    fn bound(&mut self, oriented: &[u64], outer: bool) -> u64 {
        let list = oriented
            .iter()
            .map(|o| format!("#{o}"))
            .collect::<Vec<_>>()
            .join(",");
        let lp = self.w.add(format!("EDGE_LOOP('',({list}))"));
        self.w.add(format!(
            "{}('',#{lp},.T.)",
            if outer {
                "FACE_OUTER_BOUND"
            } else {
                "FACE_BOUND"
            }
        ))
    }

    fn finish_face(&mut self, bounds: &[u64], surface: u64, same_sense: bool) {
        let list = bounds
            .iter()
            .map(|b| format!("#{b}"))
            .collect::<Vec<_>>()
            .join(",");
        let f = self.w.add(format!(
            "ADVANCED_FACE('',({list}),#{surface},.{}.)",
            if same_sense { "T" } else { "F" }
        ));
        self.faces.push(f);
    }

    /// A planar face from an outer ring (outward counter-clockwise) and ring loops
    /// for holes, as `(centre, axis index, ref index, radius, forward)`.
    pub fn plane_face(
        &mut self,
        ring: &[P3],
        holes: &[Hole],
        normal_axis: usize,
        outward_positive: bool,
        offset: &P3,
    ) {
        let mut oriented = Vec::new();
        for k in 0..ring.len() {
            let (e, fwd) = self.segment(&ring[k], &ring[(k + 1) % ring.len()]);
            oriented.push(self.oriented(e, fwd));
        }
        let mut bounds = vec![self.bound(&oriented, true)];
        for (c, a, rf, rad, fwd) in holes {
            let e = self.ring(c, *a, *rf, rad);
            let o = self.oriented(e, *fwd);
            bounds.push(self.bound(&[o], false));
        }
        let pl = self.placement(
            offset,
            &Self::unit(normal_axis),
            &Self::unit((normal_axis + 1) % 3),
        );
        let surface = self.w.add(format!("PLANE('',#{pl})"));
        self.finish_face(&bounds, surface, outward_positive);
    }

    /// The six faces of a box. `holes` maps a face index (as in `box_rings`) to ring holes.
    pub fn box_with_holes(
        &mut self,
        lo: [&str; 3],
        hi: [&str; 3],
        holes: &BTreeMap<usize, Vec<Hole>>,
    ) {
        let (lo, hi) = (lo.map(r), hi.map(r));
        let p = |x: usize, y: usize, z: usize| -> P3 {
            [
                [lo[0].clone(), hi[0].clone()][x].clone(),
                [lo[1].clone(), hi[1].clone()][y].clone(),
                [lo[2].clone(), hi[2].clone()][z].clone(),
            ]
        };
        let rings: [Vec<P3>; 6] = [
            vec![p(0, 0, 0), p(0, 0, 1), p(0, 1, 1), p(0, 1, 0)],
            vec![p(1, 0, 0), p(1, 1, 0), p(1, 1, 1), p(1, 0, 1)],
            vec![p(0, 0, 0), p(1, 0, 0), p(1, 0, 1), p(0, 0, 1)],
            vec![p(0, 1, 0), p(0, 1, 1), p(1, 1, 1), p(1, 1, 0)],
            vec![p(0, 0, 0), p(0, 1, 0), p(1, 1, 0), p(1, 0, 0)],
            vec![p(0, 0, 1), p(1, 0, 1), p(1, 1, 1), p(0, 1, 1)],
        ];
        for (index, ring) in rings.iter().enumerate() {
            let (axis, side) = (index / 2, index % 2);
            let offset = ring[0].clone();
            let none = Vec::new();
            let h = holes.get(&index).unwrap_or(&none);
            self.plane_face(ring, h, axis, side == 1, &offset);
        }
    }

    pub fn box_(&mut self, lo: [&str; 3], hi: [&str; 3]) {
        self.box_with_holes(lo, hi, &BTreeMap::new());
    }

    /// A closed cylinder along `axis` from `base` to `base + height`, with both caps.
    /// `inward` flips the wall normal, for a hole wall (use `caps = false` then).
    pub fn cylinder(
        &mut self,
        base: [&str; 3],
        axis: usize,
        height: &str,
        radius: &str,
        caps: Caps,
    ) {
        let base: P3 = base.map(r);
        let (h, rad) = (r(height), r(radius));
        let ref_axis = (axis + 1) % 3;
        let top = Self::at(&base, axis, &h);
        let bottom_ring = self.ring(&base, axis, ref_axis, &rad);
        let top_ring = self.ring(&top, axis, ref_axis, &rad);
        let pl = self.placement(&base, &Self::unit(axis), &Self::unit(ref_axis));
        let wall = self
            .w
            .add(format!("CYLINDRICAL_SURFACE('',#{pl},{})", dec(&rad)));
        let (o1, o2) = (
            self.oriented(bottom_ring, true),
            self.oriented(top_ring, false),
        );
        let (b1, b2) = (self.bound(&[o1], true), self.bound(&[o2], false));
        self.finish_face(&[b1, b2], wall, true);
        {
            for (centre, ring, up) in [(&base, bottom_ring, false), (&top, top_ring, true)] {
                if (!up && caps != Caps::Both) || caps == Caps::None {
                    continue;
                }
                let o = self.oriented(ring, up);
                let b = self.bound(&[o], true);
                let pl = self.placement(centre, &Self::unit(axis), &Self::unit(ref_axis));
                let plane = self.w.add(format!("PLANE('',#{pl})"));
                self.finish_face(&[b], plane, up);
            }
        }
    }

    /// A cylinder wall only, with its normal reversed, as a hole wall.
    pub fn hole_wall(&mut self, base: [&str; 3], axis: usize, height: &str, radius: &str) {
        let base: P3 = base.map(r);
        let (h, rad) = (r(height), r(radius));
        let ref_axis = (axis + 1) % 3;
        let top = Self::at(&base, axis, &h);
        let (bottom_ring, top_ring) = (
            self.ring(&base, axis, ref_axis, &rad),
            self.ring(&top, axis, ref_axis, &rad),
        );
        let pl = self.placement(&base, &Self::unit(axis), &Self::unit(ref_axis));
        let wall = self
            .w
            .add(format!("CYLINDRICAL_SURFACE('',#{pl},{})", dec(&rad)));
        let (o1, o2) = (
            self.oriented(bottom_ring, false),
            self.oriented(top_ring, true),
        );
        let (b1, b2) = (self.bound(&[o1], true), self.bound(&[o2], false));
        self.finish_face(&[b1, b2], wall, false);
    }

    /// A conical wall with its normal reversed, as a countersink or a chamfer at
    /// a hole's mouth: radius `r0` at `base` and `r1` at `base + height` along
    /// `axis`, written with the given semi-angle text. `base_outer` writes the
    /// rim at `base` as the face's outer bound.
    pub fn hole_cone(
        &mut self,
        base: [&str; 3],
        axis: usize,
        height: &str,
        radii: [&str; 2],
        angle: &str,
        base_outer: bool,
    ) {
        let base: P3 = base.map(r);
        let ref_axis = (axis + 1) % 3;
        let top = Self::at(&base, axis, &r(height));
        let (bottom_ring, top_ring) = (
            self.ring(&base, axis, ref_axis, &r(radii[0])),
            self.ring(&top, axis, ref_axis, &r(radii[1])),
        );
        let pl = self.placement(&base, &Self::unit(axis), &Self::unit(ref_axis));
        let wall = self
            .w
            .add(format!("CONICAL_SURFACE('',#{pl},{},{angle})", radii[0]));
        let (o1, o2) = (
            self.oriented(bottom_ring, false),
            self.oriented(top_ring, true),
        );
        let (b1, b2) = (self.bound(&[o1], base_outer), self.bound(&[o2], false));
        self.finish_face(&[b1, b2], wall, false);
    }

    /// A straight edge between two points and its use from `from` to `to`.
    pub fn line_use(&mut self, from: [&str; 3], to: [&str; 3]) -> (u64, bool) {
        self.segment(&from.map(r), &to.map(r))
    }

    /// An elliptical arc edge from `from`, at curve parameter zero, to `to`.
    /// The ellipse lies about `centre` with semi-axis `axes[0]` along
    /// `reference` and `axes[1]` along `normal` cross `reference`.
    pub fn ellipse_edge(
        &mut self,
        centre: [&str; 3],
        normal: [&str; 3],
        reference: [&str; 3],
        axes: [&str; 2],
        ends: [[&str; 3]; 2],
    ) -> u64 {
        let pl = self.placement(&centre.map(r), &normal.map(r), &reference.map(r));
        let curve = self
            .w
            .add(format!("ELLIPSE('',#{pl},{},{})", axes[0], axes[1]));
        let (v0, v1) = (self.vertex(&ends[0].map(r)), self.vertex(&ends[1].map(r)));
        self.w
            .add(format!("EDGE_CURVE('',#{v0},#{v1},#{curve},.T.)"))
    }

    /// A circular arc edge from `ends[0]`, at curve parameter zero, to `ends[1]`,
    /// about `centre` across `normal`, with `reference` towards the first end.
    pub fn arc_edge(
        &mut self,
        centre: [&str; 3],
        normal: [&str; 3],
        reference: [&str; 3],
        radius: &str,
        ends: [[&str; 3]; 2],
    ) -> u64 {
        let pl = self.placement(&centre.map(r), &normal.map(r), &reference.map(r));
        let curve = self.w.add(format!("CIRCLE('',#{pl},{radius})"));
        let (v0, v1) = (self.vertex(&ends[0].map(r)), self.vertex(&ends[1].map(r)));
        self.w
            .add(format!("EDGE_CURVE('',#{v0},#{v1},#{curve},.T.)"))
    }

    /// A plane through `origin` across `normal`.
    pub fn plane_surface(
        &mut self,
        origin: [&str; 3],
        normal: [&str; 3],
        reference: [&str; 3],
    ) -> u64 {
        let pl = self.placement(&origin.map(r), &normal.map(r), &reference.map(r));
        self.w.add(format!("PLANE('',#{pl})"))
    }

    /// A concave fillet of radius `minor` round the base of a boss of radius
    /// `boss` about `axis`, standing on the plane through `base`: a quarter
    /// torus from the plane's circle of radius `boss + minor` to the wall's
    /// circle `minor` above it.
    pub fn base_fillet(&mut self, base: [&str; 3], axis: usize, boss: &str, minor: &str) {
        let (base, boss, minor) = (base.map(r), r(boss), r(minor));
        let ref_axis = (axis + 1) % 3;
        let major = &boss + &minor;
        let foot = self.ring(&base, axis, ref_axis, &major);
        let raised = Self::at(&base, axis, &minor);
        let shoulder = self.ring(&raised, axis, ref_axis, &boss);
        let surface = self.torus_surface(&raised, axis, &major, &minor);
        let (o1, o2) = (self.oriented(foot, true), self.oriented(shoulder, false));
        let (b1, b2) = (self.bound(&[o1], true), self.bound(&[o2], false));
        self.finish_face(&[b1, b2], surface, false);
    }

    /// A cylindrical surface about the line through `origin` along `axis`.
    pub fn cylinder_surface(
        &mut self,
        origin: [&str; 3],
        axis: [&str; 3],
        reference: [&str; 3],
        radius: &str,
    ) -> u64 {
        let pl = self.placement(&origin.map(r), &axis.map(r), &reference.map(r));
        self.w
            .add(format!("CYLINDRICAL_SURFACE('',#{pl},{radius})"))
    }

    /// A face with one outer loop of edge uses, counter-clockwise seen from
    /// outside, on a surface written by another method.
    pub fn face(&mut self, uses: &[(u64, bool)], surface: u64, same_sense: bool) {
        let oriented: Vec<_> = uses.iter().map(|(e, f)| self.oriented(*e, *f)).collect();
        let bound = self.bound(&oriented, true);
        self.finish_face(&[bound], surface, same_sense);
    }

    /// A flat elliptical face about `axis`, semi-axes `a` along the next axis and `b`.
    pub fn elliptical_disc(&mut self, centre: [&str; 3], axis: usize, a: &str, b: &str) {
        let c: P3 = centre.map(r);
        let ref_axis = (axis + 1) % 3;
        let first = Self::at(&c, ref_axis, &r(a));
        let v = self.vertex(&first);
        let pl = self.placement(&c, &Self::unit(axis), &Self::unit(ref_axis));
        let ellipse = self.w.add(format!("ELLIPSE('',#{pl},{a},{b})"));
        let e = self
            .w
            .add(format!("EDGE_CURVE('',#{v},#{v},#{ellipse},.T.)"));
        let o = self.oriented(e, true);
        let bound = self.bound(&[o], true);
        let pl = self.placement(&c, &Self::unit(axis), &Self::unit(ref_axis));
        let plane = self.w.add(format!("PLANE('',#{pl})"));
        self.finish_face(&[bound], plane, true);
    }

    /// A plane face with no boundary at all.
    pub fn unbounded_plane(&mut self, origin: [&str; 3], axis: usize) {
        let o: P3 = origin.map(r);
        let pl = self.placement(&o, &Self::unit(axis), &Self::unit((axis + 1) % 3));
        let plane = self.w.add(format!("PLANE('',#{pl})"));
        self.finish_face(&[], plane, true);
    }

    /// A whole sphere face.
    pub fn sphere(&mut self, centre: [&str; 3], radius: &str) {
        let c: P3 = centre.map(r);
        let pl = self.placement(&c, &Self::unit(2), &Self::unit(0));
        let s = self
            .w
            .add(format!("SPHERICAL_SURFACE('',#{pl},{})", radius));
        self.finish_face(&[], s, true);
    }

    /// A whole torus face about `axis`.
    pub fn torus(&mut self, centre: [&str; 3], axis: usize, major: &str, minor: &str) {
        let c: P3 = centre.map(r);
        let pl = self.placement(&c, &Self::unit(axis), &Self::unit((axis + 1) % 3));
        let s = self
            .w
            .add(format!("TOROIDAL_SURFACE('',#{pl},{major},{minor})"));
        self.finish_face(&[], s, true);
    }

    fn sphere_surface(&mut self, c: &P3, axis: usize, radius: &Rational) -> u64 {
        let pl = self.placement(c, &Self::unit(axis), &Self::unit((axis + 1) % 3));
        self.w
            .add(format!("SPHERICAL_SURFACE('',#{pl},{})", dec(radius)))
    }

    fn torus_surface(&mut self, c: &P3, axis: usize, major: &Rational, minor: &Rational) -> u64 {
        let pl = self.placement(c, &Self::unit(axis), &Self::unit((axis + 1) % 3));
        self.w.add(format!(
            "TOROIDAL_SURFACE('',#{pl},{},{})",
            dec(major),
            dec(minor)
        ))
    }

    /// A flat disk on a ring, facing along `-axis` when `down`.
    fn disk(&mut self, centre: &P3, axis: usize, ref_axis: usize, ring: u64, down: bool) {
        let o = self.oriented(ring, !down);
        let b = self.bound(&[o], true);
        let pl = self.placement(centre, &Self::unit(axis), &Self::unit(ref_axis));
        let plane = self.w.add(format!("PLANE('',#{pl})"));
        self.finish_face(&[b], plane, !down);
    }

    /// A whole sphere bounded by one vertex loop at its lower pole.
    pub fn vertex_loop_sphere(&mut self, centre: [&str; 3], radius: &str) {
        let (c, rad) = (centre.map(r), r(radius));
        let pole = Self::at(&c, 2, &-&rad);
        let v = self.vertex(&pole);
        let lp = self.w.add(format!("VERTEX_LOOP('',#{v})"));
        let b = self.w.add(format!("FACE_OUTER_BOUND('',#{lp},.T.)"));
        let s = self.sphere_surface(&c, 2, &rad);
        self.finish_face(&[b], s, true);
    }

    /// A whole sphere bounded by one meridian seam used both ways.
    pub fn seam_sphere(&mut self, centre: [&str; 3], radius: &str) {
        let (c, rad) = (centre.map(r), r(radius));
        let (south, north) = (Self::at(&c, 2, &-&rad), Self::at(&c, 2, &rad));
        let (vs, vn) = (self.vertex(&south), self.vertex(&north));
        let pl = self.placement(&c, &Self::unit(1), &Self::unit(0));
        let circle = self.w.add(format!("CIRCLE('',#{pl},{})", dec(&rad)));
        let e = self
            .w
            .add(format!("EDGE_CURVE('',#{vs},#{vn},#{circle},.T.)"));
        let (a, b) = (self.oriented(e, true), self.oriented(e, false));
        let bound = self.bound(&[a, b], true);
        let s = self.sphere_surface(&c, 2, &rad);
        self.finish_face(&[bound], s, true);
    }

    /// The half of a sphere on the positive side of `axis`, closed by its equator disk.
    pub fn hemisphere(&mut self, centre: [&str; 3], axis: usize, radius: &str) {
        let (c, rad) = (centre.map(r), r(radius));
        let ref_axis = (axis + 1) % 3;
        let equator = self.ring(&c, axis, ref_axis, &rad);
        let o = self.oriented(equator, true);
        let b = self.bound(&[o], true);
        let s = self.sphere_surface(&c, axis, &rad);
        self.finish_face(&[b], s, true);
        self.disk(&c, axis, ref_axis, equator, true);
    }

    /// The half of a torus about `axis` on the positive side of its mid-plane,
    /// closed by a flat annulus.
    pub fn half_torus(&mut self, centre: [&str; 3], axis: usize, major: &str, minor: &str) {
        let (c, big, small) = (centre.map(r), r(major), r(minor));
        let ref_axis = (axis + 1) % 3;
        let outer = self.ring(&c, axis, ref_axis, &(&big + &small));
        let inner = self.ring(&c, axis, ref_axis, &(&big - &small));
        let (oo, oi) = (self.oriented(outer, true), self.oriented(inner, false));
        let (bo, bi) = (self.bound(&[oo], true), self.bound(&[oi], false));
        let s = self.torus_surface(&c, axis, &big, &small);
        self.finish_face(&[bo, bi], s, true);
        let (ao, ai) = (self.oriented(outer, false), self.oriented(inner, true));
        let (bo, bi) = (self.bound(&[ao], true), self.bound(&[ai], false));
        let pl = self.placement(&c, &Self::unit(axis), &Self::unit(ref_axis));
        let plane = self.w.add(format!("PLANE('',#{pl})"));
        self.finish_face(&[bo, bi], plane, false);
    }

    /// A circle edge about the vector `axis` through its first vertex at
    /// `centre + radius * reference`, where `reference` is a unit vector across `axis`.
    fn ring_about(&mut self, centre: &P3, axis: &P3, reference: &P3, radius: &Rational) -> u64 {
        let key = format!("{centre:?}{axis:?}{radius:?}");
        if let Some(e) = self.circle.get(&key) {
            return *e;
        }
        let first: P3 = std::array::from_fn(|i| &centre[i] + &(&reference[i] * radius));
        let v = self.vertex(&first);
        let pl = self.placement(centre, axis, reference);
        let c = self.w.add(format!("CIRCLE('',#{pl},{})", dec(radius)));
        let e = self.w.add(format!("EDGE_CURVE('',#{v},#{v},#{c},.T.)"));
        self.circle.insert(key, e);
        e
    }

    /// The half of a sphere on the positive side of the unit vector `axis`, closed
    /// by its great-circle disk. `reference` is a unit vector across `axis`.
    pub fn hemisphere_about(
        &mut self,
        centre: [&str; 3],
        axis: [&str; 3],
        reference: [&str; 3],
        radius: &str,
    ) {
        let (c, a, rf, rad) = (centre.map(r), axis.map(r), reference.map(r), r(radius));
        let equator = self.ring_about(&c, &a, &rf, &rad);
        let o = self.oriented(equator, true);
        let b = self.bound(&[o], true);
        let pl = self.placement(&c, &a, &rf);
        let s = self
            .w
            .add(format!("SPHERICAL_SURFACE('',#{pl},{})", dec(&rad)));
        self.finish_face(&[b], s, true);
        let o = self.oriented(equator, false);
        let b = self.bound(&[o], true);
        let pl = self.placement(&c, &a, &rf);
        let plane = self.w.add(format!("PLANE('',#{pl})"));
        self.finish_face(&[b], plane, false);
    }

    /// A sphere with two flat caps cut off, each by its own plane `normal . x = offset`
    /// whose circle has the given radius and a unit `reference` across the normal.
    /// Two cuts about different axes make a valid solid that is not a body of
    /// revolution.
    pub fn sphere_with_flats(
        &mut self,
        centre: [&str; 3],
        radius: &str,
        cuts: [([&str; 3], &str, &str, [&str; 3]); 2],
    ) {
        let (c, rad) = (centre.map(r), r(radius));
        let mut bounds = Vec::new();
        let mut discs = Vec::new();
        for (normal, offset, circle, reference) in cuts {
            let (n, rf) = (normal.map(r), reference.map(r));
            let at: P3 = std::array::from_fn(|i| &c[i] + &(&n[i] * &r(offset)));
            let ring = self.ring_about(&at, &n, &rf, &r(circle));
            let o = self.oriented(ring, false);
            bounds.push(self.bound(&[o], bounds.is_empty()));
            discs.push((at, n, rf, ring));
        }
        let pl = self.placement(&c, &Self::unit(2), &Self::unit(0));
        let s = self
            .w
            .add(format!("SPHERICAL_SURFACE('',#{pl},{})", dec(&rad)));
        self.finish_face(&bounds, s, true);
        for (at, n, rf, ring) in discs {
            let o = self.oriented(ring, true);
            let b = self.bound(&[o], true);
            let pl = self.placement(&at, &n, &rf);
            let plane = self.w.add(format!("PLANE('',#{pl})"));
            self.finish_face(&[b], plane, true);
        }
    }

    /// A cylinder along `axis` from `base` to `base + height`, closed below by a flat
    /// disk and above by a hemispherical dome of the wall's radius.
    pub fn domed_cylinder(&mut self, base: [&str; 3], axis: usize, height: &str, radius: &str) {
        let base: P3 = base.map(r);
        let (h, rad) = (r(height), r(radius));
        let ref_axis = (axis + 1) % 3;
        let top = Self::at(&base, axis, &h);
        let bottom_ring = self.ring(&base, axis, ref_axis, &rad);
        let top_ring = self.ring(&top, axis, ref_axis, &rad);
        let pl = self.placement(&base, &Self::unit(axis), &Self::unit(ref_axis));
        let wall = self
            .w
            .add(format!("CYLINDRICAL_SURFACE('',#{pl},{})", dec(&rad)));
        let (o1, o2) = (
            self.oriented(bottom_ring, true),
            self.oriented(top_ring, false),
        );
        let (b1, b2) = (self.bound(&[o1], true), self.bound(&[o2], false));
        self.finish_face(&[b1, b2], wall, true);
        self.disk(&base, axis, ref_axis, bottom_ring, true);
        let o = self.oriented(top_ring, true);
        let b = self.bound(&[o], true);
        let dome = self.sphere_surface(&top, axis, &rad);
        self.finish_face(&[b], dome, true);
    }

    /// Two spherical caps of `radius` on a common rim of radius `rim` in the plane
    /// through `centre` across `axis`, their centres `offset` below and above it:
    /// a lens with no flat face.
    pub fn lens(&mut self, centre: [&str; 3], axis: usize, offset: &str, rim: &str, radius: &str) {
        let c: P3 = centre.map(r);
        let (d, rho, rad) = (r(offset), r(rim), r(radius));
        let ref_axis = (axis + 1) % 3;
        let ring = self.ring(&c, axis, ref_axis, &rho);
        for (side, up) in [(-&d, true), (d.clone(), false)] {
            let sphere = Self::at(&c, axis, &side);
            let o = self.oriented(ring, up);
            let b = self.bound(&[o], true);
            let s = self.sphere_surface(&sphere, axis, &rad);
            self.finish_face(&[b], s, true);
        }
    }

    /// The part of a sphere between two planes across `axis`, closed by a flat disk
    /// at each. `low` and `high` give each plane's height above `centre` and the
    /// radius of its circle on the sphere.
    pub fn sphere_zone(
        &mut self,
        centre: [&str; 3],
        axis: usize,
        radius: &str,
        low: (&str, &str),
        high: (&str, &str),
    ) {
        let c: P3 = centre.map(r);
        let ref_axis = (axis + 1) % 3;
        let rad = r(radius);
        let bottom = Self::at(&c, axis, &r(low.0));
        let top = Self::at(&c, axis, &r(high.0));
        let bottom_ring = self.ring(&bottom, axis, ref_axis, &r(low.1));
        let top_ring = self.ring(&top, axis, ref_axis, &r(high.1));
        let (o1, o2) = (
            self.oriented(bottom_ring, true),
            self.oriented(top_ring, false),
        );
        let (b1, b2) = (self.bound(&[o1], true), self.bound(&[o2], false));
        let s = self.sphere_surface(&c, axis, &rad);
        self.finish_face(&[b1, b2], s, true);
        self.disk(&bottom, axis, ref_axis, bottom_ring, true);
        let o = self.oriented(top_ring, true);
        let b = self.bound(&[o], true);
        let pl = self.placement(&top, &Self::unit(axis), &Self::unit(ref_axis));
        let plane = self.w.add(format!("PLANE('',#{pl})"));
        self.finish_face(&[b], plane, true);
    }

    /// The part of a torus about `axis` above the plane `lift` over its mid-plane,
    /// closed by a flat annulus between that plane's two circles on the torus.
    pub fn torus_cap(
        &mut self,
        centre: [&str; 3],
        axis: usize,
        major: &str,
        minor: &str,
        lift: &str,
        circles: (&str, &str),
    ) {
        let (c, big, small) = (centre.map(r), r(major), r(minor));
        let ref_axis = (axis + 1) % 3;
        let raised = Self::at(&c, axis, &r(lift));
        let outer = self.ring(&raised, axis, ref_axis, &r(circles.1));
        let inner = self.ring(&raised, axis, ref_axis, &r(circles.0));
        let (oo, oi) = (self.oriented(outer, true), self.oriented(inner, false));
        let (bo, bi) = (self.bound(&[oo], true), self.bound(&[oi], false));
        let s = self.torus_surface(&c, axis, &big, &small);
        self.finish_face(&[bo, bi], s, true);
        let (ao, ai) = (self.oriented(outer, false), self.oriented(inner, true));
        let (bo, bi) = (self.bound(&[ao], true), self.bound(&[ai], false));
        let pl = self.placement(&raised, &Self::unit(axis), &Self::unit(ref_axis));
        let plane = self.w.add(format!("PLANE('',#{pl})"));
        self.finish_face(&[bo, bi], plane, false);
    }

    /// The half of a torus about `z` with positive `y`, closed by two meridian disks.
    pub fn meridian_half_torus(&mut self, centre: [&str; 3], major: &str, minor: &str) {
        let (c, big, small) = (centre.map(r), r(major), r(minor));
        let mut rings = Vec::new();
        for side in [&big, &-&big] {
            let mc = Self::at(&c, 0, side);
            rings.push((self.ring(&mc, 1, 0, &small), mc));
        }
        let bounds: Vec<u64> = rings
            .iter()
            .map(|(e, _)| {
                let o = self.oriented(*e, true);
                self.bound(&[o], true)
            })
            .collect();
        let s = self.torus_surface(&c, 2, &big, &small);
        self.finish_face(&bounds, s, true);
        for (e, mc) in rings {
            self.disk(&mc, 1, 0, e, true);
        }
    }

    /// A convex torus sector about z, between two radial unit directions.
    pub fn torus_sector(
        &mut self,
        centre: [&str; 3],
        major: &str,
        minor: &str,
        rays: [[&str; 2]; 2],
    ) {
        let (c, big, small) = (centre.map(r), r(major), r(minor));
        let mut bounds = Vec::new();
        let mut disks = Vec::new();
        for (index, ray) in rays.into_iter().enumerate() {
            let [x, y] = ray.map(r);
            let radial = [x.clone(), y.clone(), r("0")];
            let normal = if index == 0 {
                [y, -x, r("0")]
            } else {
                [-y, x, r("0")]
            };
            let at = std::array::from_fn(|i| &c[i] + &(&big * &radial[i]));
            let ring = self.ring_about(&at, &normal, &radial, &small);
            let o = self.oriented(ring, false);
            bounds.push(self.bound(&[o], true));
            disks.push((at, normal, radial, ring));
        }
        let surface = self.torus_surface(&c, 2, &big, &small);
        self.finish_face(&bounds, surface, true);
        for (at, normal, radial, ring) in disks {
            let o = self.oriented(ring, true);
            let bound = self.bound(&[o], true);
            let placement = self.placement(&at, &normal, &radial);
            let plane = self.w.add(format!("PLANE('',#{placement})"));
            self.finish_face(&[bound], plane, true);
        }
    }

    /// A cone on `z` from `base`: radius `r0` at the base, written with the given
    /// semi-angle text, closed by a top rim of radius `r1` or, when `r1` is
    /// `None`, by a vertex loop at `apex_z`. Caps close every rim.
    pub fn cone(
        &mut self,
        base: [&str; 3],
        r0: &str,
        angle: &str,
        top: Result<(&str, &str), &str>,
    ) {
        let base: P3 = base.map(r);
        let bottom = self.ring(&base, 2, 0, &r(r0));
        let pl = self.placement(&base, &Self::unit(2), &Self::unit(0));
        let wall = self
            .w
            .add(format!("CONICAL_SURFACE('',#{pl},{r0},{angle})"));
        // With an apex below the base, the wall lies under its rim.
        let below = top.is_err();
        let o1 = self.oriented(bottom, !below);
        let b1 = self.bound(&[o1], true);
        let mut caps = vec![(base.clone(), bottom, below)];
        let b2 = match top {
            Ok((height, r1)) => {
                let top_centre = Self::at(&base, 2, &r(height));
                let ring = self.ring(&top_centre, 2, 0, &r(r1));
                caps.push((top_centre, ring, true));
                let o2 = self.oriented(ring, false);
                self.bound(&[o2], false)
            }
            Err(apex_height) => {
                let apex = Self::at(&base, 2, &r(apex_height));
                let v = self.vertex(&apex);
                let lp = self.w.add(format!("VERTEX_LOOP('',#{v})"));
                self.w.add(format!("FACE_BOUND('',#{lp},.T.)"))
            }
        };
        self.finish_face(&[b1, b2], wall, true);
        for (centre, ring, up) in caps {
            self.disk(&centre, 2, 0, ring, !up);
        }
    }

    pub fn finish(self) -> String {
        self.document(false)
    }

    pub fn finish_product(self) -> String {
        self.document(true)
    }

    fn document(mut self, product: bool) -> String {
        let list = self
            .faces
            .iter()
            .map(|f| format!("#{f}"))
            .collect::<Vec<_>>()
            .join(",");
        let shell = self.w.add(format!("CLOSED_SHELL('',({list}))"));
        let solid = self.w.add(format!("MANIFOLD_SOLID_BREP('soup',#{shell})"));
        let unit = solid + 2;
        let context = self.w.add(format!("( GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNIT_ASSIGNED_CONTEXT((#{unit})) REPRESENTATION_CONTEXT('',''))"));
        self.w
            .add("( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.) )".into());
        if product {
            let rep = self.w.add(format!(
                "ADVANCED_BREP_SHAPE_REPRESENTATION('',(#{solid}),#{context})"
            ));
            let app = self.w.add("APPLICATION_CONTEXT('mechanical')".into());
            let pc = self
                .w
                .add(format!("PRODUCT_CONTEXT('',#{app},'mechanical')"));
            let product = self.w.add(format!("PRODUCT('stock','stock','',(#{pc}))"));
            let formation = self
                .w
                .add(format!("PRODUCT_DEFINITION_FORMATION('','',#{product})"));
            let dc = self
                .w
                .add(format!("PRODUCT_DEFINITION_CONTEXT('',#{app},'design')"));
            let definition = self.w.add(format!(
                "PRODUCT_DEFINITION('design','',#{formation},#{dc})"
            ));
            let shape = self
                .w
                .add(format!("PRODUCT_DEFINITION_SHAPE('','',#{definition})"));
            self.w
                .add(format!("SHAPE_DEFINITION_REPRESENTATION(#{shape},#{rep})"));
        }
        let mut out = String::from("ISO-10303-21;\nHEADER;\nENDSEC;\nDATA;\n");
        for (i, line) in self.w.lines.iter().enumerate() {
            out.push_str(&format!("#{}={};\n", i + 1, line));
        }
        out.push_str("ENDSEC;\nEND-ISO-10303-21;\n");
        out
    }
}
