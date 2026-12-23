//! Flats and cylinders refitted through a file's own vertices.
//!
//! A file written from binary floating point holds each vertex once and each
//! carrier apart from it, so a flat or a hole can miss its own vertices by the
//! last digit. [`refit`] keeps every written vertex. It puts each flat through
//! its vertices, moves each cylinder's axis and squared radius so that its
//! vertices lie on it, and rebuilds the lines and circles between them. A
//! squared radius may be a rational whose root is not, so the result is built
//! geometry and not a corrected file.
//!
//! Nothing is admitted on closeness. Every rebuilt edge is proved on both its
//! ends and on every face that uses it in rational arithmetic, and any miss
//! refuses the solid. The movement of each whole face is then bounded and must
//! stay inside the tolerance the file states for itself, and inside a tenth of
//! the solid's smallest edge or radius.

use std::collections::{BTreeMap, BTreeSet};

use catallax_numbers::{Decider, Rational, Real, Sign};
use catallax_shapes::{Circle, Curve as GeomCurve, Cylinder, Line, Plane, Surface as Carrier};

use super::derived::{Derived, gap};
use super::{chains, check_on_surface, on_written_curve, point, vector};
use crate::exact::{cross, dot, is_zero, sub};
use crate::gap::sqrt_enclosure;
use crate::{
    Curve, Face, FaceTolerance, ImportRefusal, OrientedEdge, Placement, Solid, Surface, Vec3,
};

/// A face's carrier after the refit.
#[derive(Clone)]
enum Fit {
    /// The written carrier already holds its vertices, or cannot move.
    Written,
    Plane {
        origin: Vec3,
        normal: Vec3,
    },
    Cylinder(Axis),
}

/// A cylinder by a point on its axis, its direction and its squared radius.
#[derive(Clone)]
struct Axis {
    origin: Vec3,
    direction: Vec3,
    radius2: Rational,
}

/// One edge and the faces that use it.
type Users<'f> = BTreeMap<&'f str, (&'f OrientedEdge, Vec<usize>)>;

/// A refitted solid and the proven movement of each face that moved.
pub(crate) struct Refit {
    pub derived: Derived,
    pub tolerances: Vec<FaceTolerance>,
}

fn along(origin: &Vec3, direction: &Vec3, t: &Rational) -> Vec3 {
    std::array::from_fn(|i| &origin[i] + &(&direction[i] * t))
}

fn half() -> Rational {
    Rational::from_ratio(1, 2).expect("nonzero")
}

fn times(q: Rational, n: i64) -> Rational {
    &q * &Rational::from_i64(n)
}

/// An upper bound on the square root of a non-negative rational.
fn root(squared: &Rational) -> Rational {
    sqrt_enclosure(squared).1
}

/// An upper bound on the difference of two radii given by their squares.
fn radius_change(written: &Rational, squared: &Rational) -> Rational {
    // |a - b| = |a^2 - b^2| / (a + b) <= |a^2 - b^2| / a.
    &(&(written * written) - squared).abs() / written
}

/// An upper bound on the sine of the angle between two directions.
fn sine(a: &Vec3, b: &Vec3) -> Rational {
    let across = cross(a, b);
    if is_zero(&across) {
        return Rational::zero();
    }
    root(&(&dot(&across, &across) / &(&dot(a, a) * &dot(b, b))))
}

/// The edges of a face that bound it: its seams are not part of the solid.
fn boundary(face: &Face) -> Result<Vec<&OrientedEdge>, ImportRefusal> {
    let mut edges = Vec::new();
    for bound in &face.loops {
        for chain in chains(&face.name, bound.orientation, &bound.edges)? {
            edges.extend(chain.into_iter().map(|(edge, _)| edge));
        }
    }
    Ok(edges)
}

fn vertices<'f>(edges: &[&'f OrientedEdge]) -> Vec<&'f Vec3> {
    let mut out: Vec<&Vec3> = Vec::new();
    for edge in edges {
        for p in [&edge.start.point, &edge.end.point] {
            if !out.contains(&p) {
                out.push(p);
            }
        }
    }
    out
}

/// The plane through a flat's vertices, facing the way the written one does.
fn fit_plane(written: &Placement, points: &[&Vec3]) -> Option<Fit> {
    let holds = |origin: &Vec3, normal: &Vec3| {
        points
            .iter()
            .all(|p| dot(&sub(p, origin), normal).is_zero())
    };
    if holds(&written.origin, &written.axis) {
        return Some(Fit::Written);
    }
    let first = points[0];
    let spread = |p: &Vec3| {
        let d = sub(p, first);
        dot(&d, &d)
    };
    let far = points.iter().max_by_key(|p| spread(p))?;
    let side = sub(far, first);
    let area = |p: &Vec3| {
        let n = cross(&side, &sub(p, first));
        dot(&n, &n)
    };
    let third = points.iter().max_by_key(|p| area(p))?;
    let mut normal = cross(&side, &sub(third, first));
    if is_zero(&normal) {
        // One vertex or a row of them turns nothing: the plane only shifts.
        normal = written.axis.clone();
    } else if dot(&normal, &written.axis).sign() == Sign::Negative {
        normal = normal.map(|c| -c);
    }
    holds(first, &normal).then(|| Fit::Plane {
        origin: first.clone(),
        normal,
    })
}

/// The cylinder through `points` whose axis is parallel to every direction in
/// `parallel`, with its axis as near the written one as the points allow.
fn fit_cylinder(
    written: &Placement,
    radius: &Rational,
    points: &[&Vec3],
    parallel: &[Vec3],
) -> Option<Fit> {
    let fits = |a: &Vec3| parallel.iter().all(|d| is_zero(&cross(d, a)));
    let mut direction = written.axis.clone();
    if !fits(&direction) {
        let found = parallel.iter().find(|d| fits(d))?.clone();
        direction = if dot(&found, &direction).sign() == Sign::Negative {
            found.map(|c| -c)
        } else {
            found
        };
    }
    let length2 = dot(&direction, &direction);
    if length2.is_zero() {
        return None;
    }
    // The vertices seen along the axis.
    let mut seen: Vec<Vec3> = Vec::new();
    for p in points {
        let height = &dot(&sub(p, &written.origin), &direction) / &length2;
        let flat = along(p, &direction, &-height);
        if !seen.contains(&flat) {
            seen.push(flat);
        }
    }
    let distance2 = |centre: &Vec3, p: &Vec3| {
        let d = sub(p, centre);
        dot(&d, &d)
    };
    let turned = !is_zero(&cross(&direction, &written.axis));
    let radius2 = radius * radius;
    if !turned
        && seen
            .iter()
            .all(|p| distance2(&written.origin, p) == radius2)
    {
        return Some(Fit::Written);
    }
    let start = &written.origin;
    let first = seen.first()?;
    let origin = match seen.as_slice() {
        [_] => start.clone(),
        [_, second] => {
            // The nearest axis at one distance from both.
            let chord = sub(second, first);
            let middle = along(first, &chord, &half());
            let t = &dot(&sub(&middle, start), &chord) / &dot(&chord, &chord);
            along(start, &chord, &t)
        }
        _ => {
            // Three well spread points fix the axis.
            let far = seen.iter().max_by_key(|p| distance2(first, p))?;
            let u = sub(far, first);
            let area = |p: &Vec3| {
                let n = cross(&u, &sub(p, first));
                dot(&n, &n)
            };
            let v = sub(seen.iter().max_by_key(|p| area(p))?, first);
            let (uu, vv, uv) = (dot(&u, &u), dot(&v, &v), dot(&u, &v));
            let area2 = &(&uu * &vv) - &(&uv * &uv);
            if area2.is_zero() {
                return None;
            }
            let (a, b) = (&uu * &half(), &vv * &half());
            let s = &(&(&a * &vv) - &(&b * &uv)) / &area2;
            let t = &(&(&b * &uu) - &(&a * &uv)) / &area2;
            along(&along(first, &u, &s), &v, &t)
        }
    };
    let radius2 = distance2(&origin, first);
    seen.iter()
        .all(|p| distance2(&origin, p) == radius2)
        .then_some(Fit::Cylinder(Axis {
            origin,
            direction,
            radius2,
        }))
}

/// The solid during the refit.
struct Work<'f> {
    faces: &'f [Face],
    edges: Vec<Vec<&'f OrientedEdge>>,
    users: Users<'f>,
    fits: Vec<Fit>,
}

impl Work<'_> {
    /// The normal of a flat after the refit.
    fn normal(&self, face: usize) -> Option<&Vec3> {
        match (&self.fits[face], &self.faces[face].surface) {
            (Fit::Plane { normal, .. }, _) => Some(normal),
            (_, Surface::Plane(p)) => Some(&p.axis),
            _ => None,
        }
    }

    /// A cylindrical face's cylinder after the refit.
    fn cylinder(&self, face: usize) -> Option<Axis> {
        match (&self.fits[face], &self.faces[face].surface) {
            (Fit::Cylinder(axis), _) => Some(axis.clone()),
            (_, Surface::Cylinder(p, r)) => Some(Axis {
                origin: p.origin.clone(),
                direction: p.axis.clone(),
                radius2: r * r,
            }),
            _ => None,
        }
    }

    /// Whether a point lies on a flat after the refit.
    fn on_flat(&self, face: usize, p: &Vec3) -> bool {
        match (&self.fits[face], &self.faces[face].surface) {
            (Fit::Plane { origin, normal }, _) => dot(&sub(p, origin), normal).is_zero(),
            (_, Surface::Plane(plane)) => dot(&sub(p, &plane.origin), &plane.axis).is_zero(),
            _ => false,
        }
    }

    /// Fits each cylinder, giving the faces of one written cylinder one axis
    /// where one holds them all.
    fn fit_cylinders(&mut self, dec: &mut Decider) -> Option<()> {
        let mut fitted = vec![false; self.faces.len()];
        for i in 0..self.faces.len() {
            let Surface::Cylinder(p, r) = &self.faces[i].surface else {
                continue;
            };
            if fitted[i] {
                continue;
            }
            let same = |k: &usize| {
                matches!(&self.faces[*k].surface, Surface::Cylinder(q, s)
                    if s == r
                        && is_zero(&cross(&q.axis, &p.axis))
                        && is_zero(&cross(&sub(&q.origin, &p.origin), &p.axis)))
            };
            let group: Vec<usize> = (0..self.faces.len()).filter(same).collect();
            dec.charge_work(group.len() as u64).ok()?;
            let together = self.fit_group(&group, p, r);
            for k in group {
                self.fits[k] = match &together {
                    Some(fit) => fit.clone(),
                    None => self.fit_group(&[k], p, r)?,
                };
                fitted[k] = true;
            }
        }
        Some(())
    }

    fn fit_group(&self, group: &[usize], p: &Placement, r: &Rational) -> Option<Fit> {
        let edges: Vec<&OrientedEdge> = group
            .iter()
            .flat_map(|&k| self.edges[k].iter().copied())
            .collect();
        let mut parallel = Vec::new();
        for edge in &edges {
            match &edge.curve {
                Curve::Line(..) => parallel.push(sub(&edge.end.point, &edge.start.point)),
                _ => parallel.extend(
                    self.users[edge.edge.as_str()]
                        .1
                        .iter()
                        .filter_map(|&k| self.normal(k).cloned()),
                ),
            }
        }
        fit_cylinder(p, r, &vertices(&edges), &parallel)
    }

    /// The line through an edge's vertices, proved on every face that uses it.
    fn line(&self, edge: &OrientedEdge, written: &Vec3, users: &[usize]) -> Option<GeomCurve> {
        let (s, t) = (&edge.start.point, &edge.end.point);
        let mut direction = sub(t, s);
        if is_zero(&direction) {
            return None;
        }
        if dot(&direction, written).sign() == Sign::Negative {
            direction = direction.map(|c| -c);
        }
        let on = |&i: &usize| {
            if let Some(axis) = self.cylinder(i) {
                let arm = cross(&sub(s, &axis.origin), &axis.direction);
                return is_zero(&cross(&direction, &axis.direction))
                    && dot(&arm, &arm) == &axis.radius2 * &dot(&axis.direction, &axis.direction);
            }
            self.on_flat(i, s) && self.on_flat(i, t)
        };
        users.iter().all(on).then(|| {
            GeomCurve::Line(Line {
                origin: point(s),
                dir: vector(&direction),
            })
        })
    }

    /// The circle through an edge's vertices, proved on every face that uses
    /// it. A rim of a cone, sphere or torus stays where it is written.
    fn circle(
        &self,
        edge: &OrientedEdge,
        p: &Placement,
        r: &Rational,
        users: &[usize],
    ) -> Option<Axis> {
        let (s, t) = (&edge.start.point, &edge.end.point);
        let square = |a: &Vec3, b: &Vec3| {
            let d = sub(a, b);
            dot(&d, &d)
        };
        let mut found = match users.iter().find_map(|&i| self.cylinder(i)) {
            Some(axis) => {
                let height = &dot(&sub(s, &axis.origin), &axis.direction)
                    / &dot(&axis.direction, &axis.direction);
                Axis {
                    origin: along(&axis.origin, &axis.direction, &height),
                    ..axis
                }
            }
            None => {
                let normal = users
                    .iter()
                    .find_map(|&i| self.normal(i))
                    .unwrap_or(&p.axis)
                    .clone();
                let height = &dot(&sub(s, &p.origin), &normal) / &dot(&normal, &normal);
                let mut centre = along(&p.origin, &normal, &height);
                if s != t {
                    let chord = sub(t, s);
                    let middle = along(s, &chord, &half());
                    let shift = &dot(&sub(&middle, &centre), &chord) / &dot(&chord, &chord);
                    centre = along(&centre, &chord, &shift);
                }
                Axis {
                    radius2: square(s, &centre),
                    origin: centre,
                    direction: normal,
                }
            }
        };
        for v in [s, t] {
            if !dot(&sub(v, &found.origin), &found.direction).is_zero()
                || square(v, &found.origin) != found.radius2
            {
                return None;
            }
        }
        for &i in users {
            let on = if let Some(axis) = self.cylinder(i) {
                axis.radius2 == found.radius2
                    && is_zero(&cross(&axis.direction, &found.direction))
                    && is_zero(&cross(&sub(&axis.origin, &found.origin), &axis.direction))
            } else if let Some(normal) = self.normal(i) {
                is_zero(&cross(normal, &found.direction)) && self.on_flat(i, &found.origin)
            } else {
                found.origin == p.origin
                    && is_zero(&cross(&found.direction, &p.axis))
                    && found.radius2 == r * r
                    && check_on_surface(&self.faces[i], edge).is_ok()
            };
            if !on {
                return None;
            }
        }
        if dot(&found.direction, &p.axis).sign() == Sign::Negative {
            found.direction = found.direction.map(|c| -c);
        }
        Some(found)
    }

    /// How far the refit moved a face's carrier anywhere on the face.
    fn carrier_movement(&self, face: usize) -> Rational {
        let points = vertices(&self.edges[face]);
        // Every point of the face lies within `reach` of `from`.
        let reach = |from: &Vec3| {
            let mut far = Rational::zero();
            for p in &points {
                let d = sub(p, from);
                far = far.max(root(&dot(&d, &d)));
            }
            for edge in &self.edges[face] {
                if let Curve::Circle(c, r) = &edge.curve {
                    let d = sub(&c.origin, from);
                    far = far.max(&root(&dot(&d, &d)) + &times(r.clone(), 2));
                }
            }
            far
        };
        match (&self.fits[face], &self.faces[face].surface) {
            (Fit::Plane { origin, normal }, Surface::Plane(p)) => {
                let off = dot(&sub(origin, &p.origin), &p.axis);
                let shift = root(&(&(&off * &off) / &dot(&p.axis, &p.axis)));
                &shift + &(&sine(normal, &p.axis) * &reach(origin))
            }
            (Fit::Cylinder(axis), Surface::Cylinder(p, r)) => {
                let arm = cross(&sub(&axis.origin, &p.origin), &p.axis);
                let shift = root(&(&dot(&arm, &arm) / &dot(&p.axis, &p.axis)));
                // A turn by an acute angle moves a point at distance d by less
                // than twice d times the angle's sine.
                let turn = times(&sine(&axis.direction, &p.axis) * &reach(&axis.origin), 2);
                &(&shift + &turn) + &radius_change(r, &axis.radius2)
            }
            _ => Rational::zero(),
        }
    }
}

/// How far a rebuilt line lies from the written one between its vertices.
fn line_movement(edge: &OrientedEdge, origin: &Vec3, direction: &Vec3) -> Rational {
    let length2 = dot(direction, direction);
    [&edge.start.point, &edge.end.point]
        .into_iter()
        .map(|p| {
            let arm = cross(&sub(p, origin), direction);
            root(&(&dot(&arm, &arm) / &length2))
        })
        .max()
        .expect("two ends")
}

/// How far a rebuilt arc lies from the written one. The written circle is the
/// rebuilt one shifted, turned and scaled. Its arc ends where it passes nearest
/// the vertices, which slides each end by less than three times that movement.
fn circle_movement(p: &Placement, r: &Rational, built: &Axis) -> Rational {
    let d = sub(&built.origin, &p.origin);
    let shift = root(&dot(&d, &d));
    let turn = times(&sine(&built.direction, &p.axis) * &root(&built.radius2), 2);
    times(&(&shift + &turn) + &radius_change(r, &built.radius2), 4)
}

/// The squared length of the solid's shortest chord or radius.
fn feature2(faces: &[Face]) -> Option<Rational> {
    let mut lengths = Vec::new();
    for face in faces {
        match &face.surface {
            Surface::Cylinder(_, r) | Surface::Sphere(_, r) => lengths.push(r * r),
            Surface::Torus(_, major, minor) => lengths.extend([major * major, minor * minor]),
            _ => {}
        }
        for edge in face.loops.iter().flat_map(|bound| &bound.edges) {
            if let Curve::Circle(_, r) = &edge.curve {
                lengths.push(r * r);
            }
            let chord = sub(&edge.end.point, &edge.start.point);
            lengths.push(dot(&chord, &chord));
        }
    }
    lengths
        .into_iter()
        .filter(|q| q.sign() == Sign::Positive)
        .min()
}

/// Refits a solid's flats and cylinders through its written vertices, moving
/// no face by more than the file's `stated` tolerance, of which a cleanup has
/// already used `moved_before`. `None` when nothing misses, when a miss is of
/// another kind, or when anything is left unproved.
pub(crate) fn refit(
    solid: &Solid,
    stated: &Rational,
    moved_before: &Rational,
    dec: &mut Decider,
) -> Option<Refit> {
    let faces = solid.faces.as_slice();
    let mut work = Work {
        faces,
        edges: Vec::new(),
        users: BTreeMap::new(),
        fits: vec![Fit::Written; faces.len()],
    };
    for (i, face) in faces.iter().enumerate() {
        if matches!(face.surface, Surface::BSpline(_) | Surface::Retained(_)) {
            return None;
        }
        let edges = boundary(face).ok()?;
        dec.charge_work(1 + edges.len() as u64).ok()?;
        for &edge in &edges {
            if !matches!(edge.curve, Curve::Line(..) | Curve::Circle(..)) {
                return None;
            }
            let users = &mut work.users.entry(&edge.edge).or_insert((edge, Vec::new())).1;
            if !users.contains(&i) {
                users.push(i);
            }
        }
        work.edges.push(edges);
    }
    for (i, face) in faces.iter().enumerate() {
        if let Surface::Plane(p) = &face.surface {
            let points = vertices(&work.edges[i]);
            if !points.is_empty() {
                work.fits[i] = fit_plane(p, &points)?;
            }
        }
    }
    work.fit_cylinders(dec)?;

    let mut curves = BTreeMap::new();
    let mut moved: BTreeMap<usize, Rational> = BTreeMap::new();
    for (&name, (edge, users)) in &work.users {
        dec.charge_work(1).ok()?;
        let kept = users.iter().all(|&i| {
            matches!(work.fits[i], Fit::Written) && check_on_surface(&faces[i], edge).is_ok()
        }) && on_written_curve(&edge.curve, &edge.start.point)
            && on_written_curve(&edge.curve, &edge.end.point);
        if kept {
            continue;
        }
        let (curve, movement) = match &edge.curve {
            Curve::Line(origin, direction) => (
                work.line(edge, direction, users)?,
                line_movement(edge, origin, direction),
            ),
            Curve::Circle(p, r) => {
                let built = work.circle(edge, p, r, users)?;
                let movement = circle_movement(p, r, &built);
                let curve = GeomCurve::Circle(Circle {
                    center: point(&built.origin),
                    normal: vector(&built.direction),
                    radius_sq: Real::from_rational(built.radius2),
                    ref_dir: vector(&sub(&edge.start.point, &built.origin)),
                });
                (curve, movement)
            }
            _ => return None,
        };
        curves.insert(name.to_owned(), curve);
        for &i in users {
            let most = moved.entry(i).or_insert_with(Rational::zero);
            *most = most.clone().max(movement.clone());
        }
    }

    let mut surfaces = BTreeMap::new();
    for (i, face) in faces.iter().enumerate() {
        // A flat's or cylinder's own reference direction, square to its axis.
        let square = |reference: &Vec3, axis: &Vec3| {
            let t = &dot(reference, axis) / &dot(axis, axis);
            along(reference, axis, &-t)
        };
        let carrier = match (&work.fits[i], &face.surface) {
            (Fit::Plane { origin, normal }, Surface::Plane(p)) => Carrier::Plane(Plane {
                origin: point(origin),
                normal: vector(normal),
                ref_dir: vector(&square(&p.ref_dir, normal)),
            }),
            (Fit::Cylinder(axis), Surface::Cylinder(p, _)) => Carrier::Cylinder(Cylinder {
                origin: point(&axis.origin),
                axis: vector(&axis.direction),
                radius_sq: Real::from_rational(axis.radius2.clone()),
                ref_dir: vector(&square(&p.ref_dir, &axis.direction)),
            }),
            _ => continue,
        };
        surfaces.insert(face.name.clone(), carrier);
        moved.entry(i).or_insert_with(Rational::zero);
    }
    if moved.is_empty() {
        return None;
    }

    // The boundary's movement and the carrier's bound the whole face's: where
    // a point of one face leaves the other, the boundary between them passed it.
    let limit = stated.clone().min(gap());
    let feature2 = feature2(faces)?;
    let mut tolerances = Vec::new();
    for (&i, edges) in &moved {
        dec.charge_work(1).ok()?;
        let movement = &(edges + moved_before) + &times(work.carrier_movement(i), 2);
        if movement > limit || times(&movement * &movement, 100) > feature2 {
            return None;
        }
        tolerances.push(FaceTolerance {
            solid: solid.name.clone(),
            face: faces[i].name.clone(),
            deviation_lower_mm: "0".into(),
            deviation_upper_mm: movement.to_decimal_bounds(20).1,
            approved_tolerance_mm: limit
                .to_decimal_exact()
                .unwrap_or_else(|| limit.to_decimal_bounds(20).0),
            feature_size_squared_mm2: feature2.to_string(),
        });
    }
    let names: BTreeSet<String> = moved.keys().map(|&i| faces[i].name.clone()).collect();
    Some(Refit {
        derived: Derived {
            points: BTreeMap::new(),
            surfaces,
            curves,
            sections: BTreeMap::new(),
            whole: false,
            faces: names,
        },
        tolerances,
    })
}
