//! Exact complete capped-cylinder definitions for distance features.

use catallax_numbers::{Decider, Real, Refusal, Sign};
use catallax_recipe::{EdgeName, FaceRef, Origin, Role, StepId, ThickenSide};
use catallax_shapes::{Circle, Curve, Cylinder, Ellipse, Plane, Point3, Surface};

use crate::profile::sign;

/// A complete cylindrical skin, ordered lower cap, upper cap, wall.
#[derive(Clone, Debug)]
pub struct CylinderSkin {
    /// Exact cylindrical support.
    pub cylinder: Cylinder,
    /// Axis points on the lower and upper caps.
    pub ends: [Point3; 2],
    /// Original cap and wall generators.
    pub origins: [Vec<Origin>; 3],
}

/// An exact radial cylinder band with planar normal-sweep rims.
#[derive(Clone, Debug)]
pub struct CylinderBand {
    /// Complete outer cylinder.
    pub outer: CylinderSkin,
    /// Inner cylinder, sharing the cap coordinates when the ends are rims.
    pub inner: Option<CylinderSkin>,
}

fn bad(detail: &str) -> Refusal {
    Refusal::new("distance.cylinder-domain", detail)
}
fn names(step: &StepId, originals: &[Origin], inner: bool) -> Vec<Origin> {
    originals
        .iter()
        .map(|of| Origin {
            step: step.clone(),
            role: if inner {
                Role::Inner {
                    of: Box::new(of.clone()),
                }
            } else {
                Role::Offset {
                    of: Box::new(of.clone()),
                }
            },
        })
        .collect()
}
/// Resolves face references against two caps and a wall, where each cap
/// touches only the wall.
fn select(origins: &[Vec<Origin>; 3], refs: &[FaceRef]) -> Result<[bool; 3], Refusal> {
    let mut selected = [false; 3];
    for reference in refs {
        let candidates: Vec<_> = (0..3)
            .filter(|i| {
                reference.matches_origins(&origins[*i])
                    && reference.touching.iter().all(|p| {
                        (0..3).any(|j| {
                            j != *i
                                && (*i == 2 || j == 2)
                                && origins[j].iter().any(|o| p.matches(o))
                        })
                    })
            })
            .collect();
        if candidates.is_empty() {
            return Err(Refusal::new(
                "reference.lost-face",
                format!("no cylinder face resolves {reference:?}"),
            ));
        }
        if reference.near.is_some() && candidates.len() > 1 {
            return Err(bad(
                "nearest disambiguation among cylinder trims needs exact disk and band distance",
            ));
        }
        for i in candidates {
            selected[i] = true;
        }
    }
    Ok(selected)
}

impl CylinderSkin {
    /// Recognises two complete perpendicular caps and a complete cylindrical wall.
    /// Completeness of the trim inventory is a caller obligation.
    pub fn new(
        surfaces: &[(Surface, Vec<Origin>)],
        dec: &mut Decider,
    ) -> Result<Option<Self>, Refusal> {
        if surfaces.len() != 3 {
            return Ok(None);
        }
        let mut wall = None;
        let mut caps = [None, None];
        for (i, (surface, _)) in surfaces.iter().enumerate() {
            match surface {
                Surface::Cylinder(c) if wall.is_none() => wall = Some((i, c)),
                Surface::Plane(_) => (),
                _ => return Ok(None),
            }
        }
        let Some((wall_id, cylinder)) = wall else {
            return Ok(None);
        };
        for (i, (surface, _)) in surfaces.iter().enumerate() {
            let Surface::Plane(plane) = surface else {
                continue;
            };
            if sign(&plane.normal.cross(&cylinder.axis).norm_squared(), dec)? != Sign::Zero {
                return Ok(None);
            }
            let orientation = sign(&plane.normal.dot(&cylinder.axis), dec)?;
            let slot = match orientation {
                Sign::Negative => 0,
                Sign::Positive => 1,
                Sign::Zero => return Ok(None),
            };
            if caps[slot].is_some() {
                return Ok(None);
            }
            let h = plane.origin.minus(&cylinder.origin).dot(&cylinder.axis)
                / cylinder.axis.norm_squared();
            caps[slot] = Some((i, cylinder.origin.plus(&cylinder.axis.scaled(&h))));
        }
        let [Some((lower, a)), Some((upper, b))] = caps else {
            return Ok(None);
        };
        if sign(&b.minus(&a).dot(&cylinder.axis), dec)? != Sign::Positive {
            return Ok(None);
        }
        Ok(Some(Self {
            cylinder: cylinder.clone(),
            ends: [a, b],
            origins: [
                surfaces[lower].1.clone(),
                surfaces[upper].1.clone(),
                surfaces[wall_id].1.clone(),
            ],
        }))
    }
    /// Complete outward-oriented cap and wall equations.
    pub fn surfaces(&self) -> [Surface; 3] {
        [
            Surface::Plane(Plane {
                origin: self.ends[0].clone(),
                normal: self.cylinder.axis.scaled(&Real::from_i64(-1)),
                ref_dir: self.cylinder.ref_dir.clone(),
            }),
            Surface::Plane(Plane {
                origin: self.ends[1].clone(),
                normal: self.cylinder.axis.clone(),
                ref_dir: self.cylinder.ref_dir.clone(),
            }),
            Surface::Cylinder(self.cylinder.clone()),
        ]
    }
    /// Resolves the complete caps and wall, including their circular adjacency.
    pub fn select(&self, refs: &[FaceRef]) -> Result<[bool; 3], Refusal> {
        select(&self.origins, refs)
    }
    /// Erodes exactly by radius and cap clearances. An overlarge erosion is empty.
    pub fn eroded(&self, distance: &Real, dec: &mut Decider) -> Result<Option<Self>, Refusal> {
        self.cavity(&[false; 3], distance, None, dec)
    }
    /// The largest inward erosion that still leaves material, for a closed
    /// cylinder between two perpendicular caps.
    pub fn largest_wall(&self, open: &[bool], dec: &mut Decider) -> Result<Option<Real>, Refusal> {
        if open.len() != 3 || open.iter().any(|opened| *opened) {
            return Ok(None);
        }
        let radius = self.cylinder.radius();
        let gap = self.ends[1].minus(&self.ends[0]).dot(&self.cylinder.axis);
        let length = self.cylinder.axis.norm_squared().sqrt();
        let half = &gap / &(&Real::from_i64(2) * &length);
        Ok(Some(if sign(&(&radius - &half), dec)? == Sign::Negative {
            radius
        } else {
            half
        }))
    }
    /// Distance from kept complete caps and wall, with open faces left unshifted.
    pub fn cavity(
        &self,
        open: &[bool; 3],
        t: &Real,
        step: Option<&StepId>,
        dec: &mut Decider,
    ) -> Result<Option<Self>, Refusal> {
        let mut result = self.clone();
        if !open[2] {
            let Some(Surface::Cylinder(cylinder)) =
                Surface::Cylinder(self.cylinder.clone()).parallel_support(&(-t), dec)?
            else {
                return Ok(None);
            };
            result.cylinder = cylinder;
        }
        let direction = self
            .cylinder
            .axis
            .scaled(&(&Real::one() / &self.cylinder.axis.norm_squared().sqrt()));
        for (i, opened) in open.iter().take(2).enumerate() {
            if !opened {
                result.ends[i] = result.ends[i]
                    .plus(&direction.scaled(&(t * &Real::from_i64(if i == 0 { 1 } else { -1 }))));
            }
        }
        if sign(
            &result.ends[1]
                .minus(&result.ends[0])
                .dot(&self.cylinder.axis),
            dec,
        )? != Sign::Positive
        {
            return Ok(None);
        }
        if let Some(step) = step {
            for (i, opened) in open.iter().enumerate() {
                if !opened {
                    result.origins[i] = names(step, &self.origins[i], true);
                }
            }
        }
        Ok(Some(result))
    }
    /// Normal sweep of one complete smooth face, retaining its exact circular rims.
    pub fn thicken(
        &self,
        selected: usize,
        t: &Real,
        side: ThickenSide,
        step: &StepId,
        dec: &mut Decider,
    ) -> Result<CylinderBand, Refusal> {
        let front = matches!(side, ThickenSide::Front);
        let mut outer = self.clone();
        let mut inner = None;
        if selected < 2 {
            let index = selected;
            let signum = if (index == 1) == front { 1 } else { -1 };
            let direction = self.cylinder.axis.scaled(&(t * &Real::from_i64(signum)));
            let direction =
                direction.scaled(&(&Real::one() / &self.cylinder.axis.norm_squared().sqrt()));
            let far = self.ends[index].plus(&direction);
            let far_index = if signum > 0 { 1 } else { 0 };
            outer.ends[far_index] = far;
            outer.ends[1 - far_index] = self.ends[index].clone();
            outer.origins[far_index] = names(step, &self.origins[index], false);
            outer.origins[1 - far_index] = self.origins[index].clone();
            outer.origins[2] = self.rim(index, step)?;
        } else {
            let r = self.cylinder.radius();
            let delta = if front { t.clone() } else { -t };
            let far_origins = names(step, &self.origins[2], false);
            if front {
                let Some(Surface::Cylinder(cylinder)) =
                    Surface::Cylinder(self.cylinder.clone()).parallel_support(&delta, dec)?
                else {
                    unreachable!("positive radial growth")
                };
                outer.cylinder = cylinder;
                outer.origins[2] = far_origins;
                inner = Some(self.clone());
            } else {
                let fold = t - &(&r * &Real::from_i64(2));
                match sign(&fold, dec)? {
                    Sign::Positive => {
                        let Some(Surface::Cylinder(cylinder)) =
                            Surface::Cylinder(self.cylinder.clone())
                                .parallel_support(&fold, dec)?
                        else {
                            unreachable!("positive folded growth")
                        };
                        outer.cylinder = cylinder;
                        outer.origins[2] = far_origins;
                    }
                    Sign::Zero => {
                        outer.origins[2].extend(far_origins);
                        outer.origins[2].sort();
                        outer.origins[2].dedup();
                    }
                    Sign::Negative => {
                        if let Some(Surface::Cylinder(cylinder)) =
                            Surface::Cylinder(self.cylinder.clone())
                                .parallel_support(&delta, dec)?
                        {
                            let mut hole = self.clone();
                            hole.cylinder = cylinder;
                            hole.origins[2] = far_origins;
                            inner = Some(hole);
                        }
                    }
                }
            }
            for i in 0..2 {
                outer.origins[i] = self.rim(i, step)?;
                if let Some(hole) = &mut inner {
                    hole.origins[i] = outer.origins[i].clone();
                }
            }
        }
        Ok(CylinderBand { outer, inner })
    }
    fn rim(&self, cap: usize, step: &StepId) -> Result<Vec<Origin>, Refusal> {
        let a = self.origins[cap]
            .first()
            .ok_or_else(|| bad("a cylinder rim requires named caps"))?;
        let b = self.origins[2]
            .first()
            .ok_or_else(|| bad("a cylinder rim requires a named wall"))?;
        Ok(vec![Origin {
            step: step.clone(),
            role: Role::Rim {
                edge: EdgeName::new(a.clone(), b.clone()).map_err(|e| bad(&e.to_string()))?,
            },
        }])
    }
}

/// A complete cylinder between two planar caps, ordered lower cap, upper cap,
/// wall. Each cap crosses every generator, and the caps do not meet inside
/// the cylinder, so the solid is the inside of the cylinder between the
/// insides of the caps. A cap need not be perpendicular to the axis; with
/// both caps perpendicular, this is the [`CylinderSkin`] family.
#[derive(Clone, Debug)]
pub struct CappedCylinder {
    /// Exact cylindrical support, with the material inside it.
    pub cylinder: Cylinder,
    /// Cap planes with outward normals, lower then upper along the axis.
    pub caps: [Plane; 2],
    /// Original cap and wall generators.
    pub origins: [Vec<Origin>; 3],
}

/// How far apart two caps are along the generators of a cylinder.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Gap {
    /// Apart on every generator.
    Apart,
    /// Crossing inside the cylinder.
    Crossing,
    /// No material between them on any generator.
    Empty,
}

impl CappedCylinder {
    /// Recognises two complete caps and a complete cylindrical wall from
    /// their outward supports. Completeness of the trim inventory is a caller
    /// obligation.
    pub fn new(
        surfaces: &[(Surface, Vec<Origin>)],
        dec: &mut Decider,
    ) -> Result<Option<Self>, Refusal> {
        if surfaces.len() != 3 {
            return Ok(None);
        }
        let mut wall = None;
        let mut planes = Vec::new();
        for (i, (surface, _)) in surfaces.iter().enumerate() {
            match surface {
                Surface::Cylinder(c) if wall.is_none() => wall = Some((i, c)),
                Surface::Plane(plane) => planes.push((i, plane)),
                _ => return Ok(None),
            }
        }
        let (Some((wall_id, cylinder)), [first, second]) = (wall, planes.as_slice()) else {
            return Ok(None);
        };
        let mut caps = [None, None];
        for (i, plane) in [first, second] {
            let slot = match sign(&plane.normal.dot(&cylinder.axis), dec)? {
                Sign::Negative => 0,
                Sign::Positive => 1,
                Sign::Zero => return Ok(None),
            };
            if caps[slot].is_some() {
                return Ok(None);
            }
            caps[slot] = Some((*i, (*plane).clone()));
        }
        let [Some((lower, low)), Some((upper, high))] = caps else {
            return Ok(None);
        };
        let skin = Self {
            cylinder: cylinder.clone(),
            caps: [low, high],
            origins: [
                surfaces[lower].1.clone(),
                surfaces[upper].1.clone(),
                surfaces[wall_id].1.clone(),
            ],
        };
        Ok((skin.gap(dec)? == Gap::Apart).then_some(skin))
    }

    /// On the generator through `origin + r` with `r` perpendicular to the
    /// axis `a`, cap `i` lies at the axis parameter `s_i - m_i . r`, with
    /// `s_i = n_i . (o_i - origin) / (n_i . a)` and `m_i = n_i / (n_i . a)`.
    /// The gap `C - m . r` between the caps, with `C = s_1 - s_0` and
    /// `m = m_1 - m_0`, has `m . a = 0`, so over the circle `|r| = R` it
    /// runs between `C - R |m|` and `C + R |m|`.
    fn gap(&self, dec: &mut Decider) -> Result<Gap, Refusal> {
        let axis = &self.cylinder.axis;
        let crossing = |plane: &Plane| {
            let along = plane.normal.dot(axis);
            (
                plane.normal.dot(&plane.origin.minus(&self.cylinder.origin)) / along.clone(),
                plane.normal.scaled(&(Real::one() / along)),
            )
        };
        let (s0, m0) = crossing(&self.caps[0]);
        let (s1, m1) = crossing(&self.caps[1]);
        let centre = &s1 - &s0;
        let reach = &self.cylinder.radius_sq * &m1.minus(&m0).norm_squared();
        let square = centre.square();
        Ok(match sign(&centre, dec)? {
            Sign::Positive if sign(&(&square - &reach), dec)? == Sign::Positive => Gap::Apart,
            Sign::Positive => Gap::Crossing,
            Sign::Zero if sign(&reach, dec)? == Sign::Zero => Gap::Empty,
            Sign::Zero => Gap::Crossing,
            Sign::Negative if sign(&(&square - &reach), dec)? != Sign::Negative => Gap::Empty,
            Sign::Negative => Gap::Crossing,
        })
    }

    fn perpendicular(&self, cap: usize, dec: &mut Decider) -> Result<bool, Refusal> {
        Ok(sign(
            &self.caps[cap]
                .normal
                .cross(&self.cylinder.axis)
                .norm_squared(),
            dec,
        )? == Sign::Zero)
    }

    /// Complete outward-oriented cap and wall equations.
    pub fn surfaces(&self) -> [Surface; 3] {
        [
            Surface::Plane(self.caps[0].clone()),
            Surface::Plane(self.caps[1].clone()),
            Surface::Cylinder(self.cylinder.clone()),
        ]
    }

    /// Resolves the complete caps and wall, including their adjacency.
    pub fn select(&self, refs: &[FaceRef]) -> Result<[bool; 3], Refusal> {
        select(&self.origins, refs)
    }

    /// The closed curve where cap `cap` meets the wall, running anticlockwise
    /// about the axis: a circle where the cap is perpendicular to the axis,
    /// otherwise an ellipse whose major axis is the axis seen in the cap.
    pub fn section(&self, cap: usize, dec: &mut Decider) -> Result<Curve, Refusal> {
        let plane = &self.caps[cap];
        let axis = &self.cylinder.axis;
        let along = plane.normal.dot(axis);
        let height = plane.normal.dot(&plane.origin.minus(&self.cylinder.origin)) / along.clone();
        let center = self.cylinder.origin.plus(&axis.scaled(&height));
        let major_dir = axis.minus(
            &plane
                .normal
                .scaled(&(&along / &plane.normal.norm_squared())),
        );
        if sign(&major_dir.norm_squared(), dec)? == Sign::Zero {
            return Ok(Curve::Circle(Circle {
                center,
                normal: axis.clone(),
                radius_sq: self.cylinder.radius_sq.clone(),
                ref_dir: self.cylinder.ref_dir.clone(),
            }));
        }
        let normal = if sign(&along, dec)? == Sign::Negative {
            plane.normal.scaled(&Real::from_i64(-1))
        } else {
            plane.normal.clone()
        };
        let stretch = &(axis.norm_squared() * plane.normal.norm_squared()) / &along.square();
        Ok(Curve::Ellipse(Ellipse {
            center,
            normal,
            major_dir,
            major_sq: &self.cylinder.radius_sq * &stretch,
            minor_sq: self.cylinder.radius_sq.clone(),
        }))
    }

    /// Erodes exactly by the radius and both cap clearances. An overlarge
    /// erosion is empty.
    pub fn eroded(&self, distance: &Real, dec: &mut Decider) -> Result<Option<Self>, Refusal> {
        self.cavity(&[false; 3], distance, None, dec)
    }

    /// The material farther than `t` from the kept caps and wall, with open
    /// faces left in place. From any point of the solid, the segment to its
    /// nearest point on a kept support must not leave through an open face,
    /// or the cavity would need a pipe about that face's rim; such openings
    /// refuse. `None` when the cavity is empty.
    pub fn cavity(
        &self,
        open: &[bool; 3],
        t: &Real,
        step: Option<&StepId>,
        dec: &mut Decider,
    ) -> Result<Option<Self>, Refusal> {
        for cap in 0..2 {
            if !open[cap] {
                continue;
            }
            // The wall's nearest points lie straight out from the axis.
            if !open[2] && !self.perpendicular(cap, dec)? {
                return Err(bad(
                    "an open cap at an angle to the kept wall meets it at more than a right angle on one side, where the cavity needs a pipe about the cap's rim",
                ));
            }
            let other = 1 - cap;
            if !open[other]
                && sign(&self.caps[cap].normal.dot(&self.caps[other].normal), dec)?
                    == Sign::Positive
            {
                return Err(bad(
                    "an open cap leaning over the kept cap needs a pipe about its rim",
                ));
            }
        }
        if open[2] {
            for cap in 0..2 {
                if !open[cap] && !self.perpendicular(cap, dec)? {
                    return Err(bad(
                        "an open wall beside a kept cap at an angle to it needs a pipe about the cap's rim",
                    ));
                }
            }
        }
        let mut result = self.clone();
        if !open[2] {
            let Some(Surface::Cylinder(cylinder)) =
                Surface::Cylinder(self.cylinder.clone()).parallel_support(&(-t), dec)?
            else {
                return Ok(None);
            };
            result.cylinder = cylinder;
        }
        for (cap, opened) in open.iter().take(2).enumerate() {
            if !opened {
                let plane = &self.caps[cap];
                let unit = Real::one() / plane.normal.norm_squared().sqrt();
                let inward = plane
                    .normal
                    .scaled(&(t * &unit))
                    .scaled(&Real::from_i64(-1));
                result.caps[cap].origin = plane.origin.plus(&inward);
            }
        }
        match result.gap(dec)? {
            Gap::Apart => {}
            Gap::Empty => return Ok(None),
            Gap::Crossing => {
                return Err(bad(
                    "the inset caps meet inside the inset wall, so the cavity is no complete capped cylinder",
                ));
            }
        }
        if let Some(step) = step {
            for (i, opened) in open.iter().enumerate() {
                if !opened {
                    result.origins[i] = names(step, &self.origins[i], true);
                }
            }
        }
        Ok(Some(result))
    }
}
