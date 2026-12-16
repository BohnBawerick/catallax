//! An open infinite prism or cylinder missing every face of a bounded solid
//! is outside it: every point can escape to infinity along a generator.
//! This includes the ends of the opening, not just the apparent inner wall.
use super::*;
use catallax_shapes::RPoint3;

struct Passage<'a> {
    axis: usize,
    centre: [Rational; 3],
    section: Section<'a>,
}

enum Section<'a> {
    Disk(Rational),
    Rectangle(&'a BoundingBox),
}

fn coords(p: &Point3) -> Option<[Rational; 3]> {
    Some([p.x.as_rational()?, p.y.as_rational()?, p.z.as_rational()?])
}

impl Passage<'_> {
    fn transverse(&self) -> [usize; 2] {
        [(self.axis + 1) % 3, (self.axis + 2) % 3]
    }

    fn misses(&self, b: &BoundingBox) -> bool {
        match &self.section {
            Section::Rectangle(r) => self
                .transverse()
                .into_iter()
                .any(|i| b.min[i] >= r.max[i] || b.max[i] <= r.min[i]),
            Section::Disk(radius) => {
                let [x, y] = self.transverse().map(|i| {
                    (&b.min[i] - &self.centre[i])
                        .max(&self.centre[i] - &b.max[i])
                        .max(Rational::zero())
                });
                &(&x * &x) + &(&y * &y) >= radius * radius
            }
        }
    }

    fn coaxial(&self, origin: &Point3, axis: &Vector3) -> bool {
        axis_index(axis) == Some(self.axis)
            && coords(origin).is_some_and(|p| {
                self.transverse()
                    .into_iter()
                    .all(|i| p[i] == self.centre[i])
            })
    }

    fn misses_face(
        &self,
        model: &Model,
        scratch: &mut Model,
        face: FaceId,
        dec: &mut Decider,
    ) -> Option<bool> {
        let f = model.face(face);
        let surface = model.geom().surface(f.surface);
        if let Section::Disk(r) = &self.section {
            match surface {
                Surface::Cylinder(c) if self.coaxial(&c.origin, &c.axis) => {
                    return Some(c.radius_sq.as_rational()? >= r * r);
                }
                Surface::Torus(t) if self.coaxial(&t.center, &t.axis) => {
                    return Some(&t.major.as_rational()? - &t.minor.as_rational()? >= *r);
                }
                _ => {}
            }
        }
        if let Surface::BSpline(s) = surface {
            if !finite(surface) {
                return None;
            }
            // The complete ring's box fills its bore. Local positive-weight
            // hulls retain the opening without sampling the fitted skin.
            let net = s.carrier();
            let [p, q] = net.degrees();
            let columns = net.control_count()[1];
            for [u, v] in net.span_indices() {
                let mut hull = Hull::default();
                for i in u - p..=u {
                    for j in v - q..=v {
                        let k = i * columns + j;
                        if dec.enclose_budgeted_at(&net.weights()[k], BITS).ok()?.lo()
                            <= Rational::zero()
                        {
                            return None;
                        }
                        hull.point(&enclose_point(&net.controls()[k], dec)?, &Rational::zero());
                    }
                }
                if !self.misses(&hull.0?) {
                    return Some(false);
                }
            }
            return Some(true);
        }
        if outer_box(model, face, dec).is_some_and(|b| self.misses(&b)) {
            return Some(true);
        }
        let Surface::Plane(plane) = surface else {
            return None;
        };
        if axis_index(&plane.normal)? != self.axis {
            return None;
        }
        // A connected cross section missing every trim is either wholly
        // inside or wholly outside this end face. A blind hole fails here.
        for &lp in &f.loops {
            let Loop::Coedges(cs) = model.loop_(lp) else {
                return None;
            };
            for &coedge in cs {
                let id = model.coedge(coedge).edge;
                let edge = model.edge(id);
                if let Section::Disk(r) = &self.section
                    && let Curve::Circle(c) = model.geom().curve(edge.curve)
                    && self.coaxial(&c.center, &c.normal)
                {
                    let pad = edge
                        .tolerance
                        .as_ref()
                        .map_or(Rational::zero(), |t| t.mm().clone());
                    let limit = r + &pad;
                    if c.radius_sq.as_rational()? >= &limit * &limit {
                        continue;
                    }
                }
                if !self.misses(&edge_box(model, id, dec)?) {
                    return Some(false);
                }
            }
        }
        let mut point = self.centre.clone();
        point[self.axis] = coords(&plane.origin)?[self.axis].clone();
        let [x, y, z] = point;
        Some(!catallax_boolean::face_contains(scratch, face, &RPoint3::new(x, y, z), dec).ok()?)
    }

    fn open(&self, model: &Model, scratch: &mut Model, host: BodyId, dec: &mut Decider) -> bool {
        model
            .faces_of_body(host)
            .into_iter()
            .all(|face| self.misses_face(model, scratch, face, dec) == Some(true))
    }
}

fn pin(model: &Model, body: BodyId) -> Option<Passage<'static>> {
    let faces = model.faces_of_body(body);
    let wall = faces
        .iter()
        .find_map(|&f| match model.geom().surface(model.face(f).surface) {
            Surface::Cylinder(c) => Some(c),
            _ => None,
        })?;
    let radius = wall.radius_sq.as_rational()?;
    let disk = Passage {
        axis: axis_index(&wall.axis)?,
        centre: coords(&wall.origin)?,
        section: Section::Disk(rational_sqrt(&radius)?),
    };
    // Planar caps lie in the convex hull of their rims.
    for face in faces {
        match model.geom().surface(model.face(face).surface) {
            Surface::Plane(_) => {}
            Surface::Cylinder(c)
                if disk.coaxial(&c.origin, &c.axis) && c.radius_sq.as_rational()? <= radius => {}
            _ => return None,
        }
    }
    for id in model.edges_of_body(body) {
        let edge = model.edge(id);
        let Curve::Circle(c) = model.geom().curve(edge.curve) else {
            return None;
        };
        if edge.tolerance.is_some()
            || !disk.coaxial(&c.center, &c.normal)
            || c.radius_sq.as_rational()? > radius
        {
            return None;
        }
    }
    Some(disk)
}

pub(in crate::queries) fn passage(
    model: &Model,
    scratch: &mut Model,
    first: BodyId,
    second: BodyId,
    dec: &mut Decider,
) -> Option<Rational> {
    if model.tolerant_entity(first).is_some() || model.tolerant_entity(second).is_some() {
        return None;
    }
    for (insert, host) in [(first, second), (second, first)] {
        if let Some(mut disk) = pin(model, insert) {
            for face in model.faces_of_body(host) {
                let Surface::Cylinder(c) = model.geom().surface(model.face(face).surface) else {
                    continue;
                };
                if disk.coaxial(&c.origin, &c.axis)
                    && let Some(r) = c.radius_sq.as_rational().and_then(|s| rational_sqrt(&s))
                    && let Section::Disk(pin_radius) = &disk.section
                    && r >= *pin_radius
                {
                    let floor = &r - pin_radius;
                    let old = std::mem::replace(&mut disk.section, Section::Disk(r));
                    if disk.open(model, scratch, host, dec) {
                        return Some(floor);
                    }
                    disk.section = old;
                }
            }
        }
    }
    for (insert, host) in [(first, second), (second, first)] {
        if model.faces_of_body(insert).iter().any(|&f| {
            !matches!(
                model.geom().surface(model.face(f).surface),
                Surface::Plane(_)
            )
        }) {
            continue;
        }
        let Some(bounds) = proven_box(model, insert, dec) else {
            continue;
        };
        let mut window = Passage {
            axis: 0,
            centre: std::array::from_fn(|i| {
                &(&bounds.min[i] + &bounds.max[i]) / &Rational::from(2)
            }),
            section: Section::Rectangle(&bounds),
        };
        for axis in 0..3 {
            window.axis = axis;
            if window.open(model, scratch, host, dec) {
                return Some(Rational::zero());
            }
        }
    }
    None
}
