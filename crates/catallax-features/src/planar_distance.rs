//! Exact reductions of distance features on a proved convex planar skin.

use catallax_numbers::{Decider, Real, Refusal, Sign};
use catallax_recipe::{EdgeName, Origin, Role, StepId, ThickenSide};
use catallax_shapes::{Plane, Point3, Surface, Vector3};

use crate::{
    polyhedron::{ConvexCell, PlaneFace},
    profile::sign,
};

fn bad(detail: &str) -> Refusal {
    Refusal::new("distance.planar-domain", detail)
}
fn shifted(face: &PlaneFace, d: &Real, dec: &mut Decider) -> Result<PlaneFace, Refusal> {
    let Some(Surface::Plane(plane)) =
        Surface::Plane(face.plane.clone()).parallel_support(d, dec)?
    else {
        unreachable!("a plane parallel never collapses")
    };
    Ok(PlaneFace {
        plane,
        origins: face.origins.clone(),
    })
}

impl ConvexCell {
    /// The largest inward distance with a point left in the cell. A kept face
    /// moves inward by that distance; an open face holds its original plane.
    pub fn largest_wall(&self, open: &[bool], dec: &mut Decider) -> Result<Option<Real>, Refusal> {
        if open.len() != self.faces.len() || self.faces.len() < 4 {
            return Ok(None);
        }
        let coordinates = |p: &Point3| Vector3::new(p.x.clone(), p.y.clone(), p.z.clone());
        let rows: Vec<([Real; 3], Real, Real)> = self
            .faces
            .iter()
            .enumerate()
            .map(|(i, face)| {
                let plane = &face.plane;
                let height = plane.normal.dot(&coordinates(&plane.origin));
                let reach = if open[i] {
                    Real::zero()
                } else {
                    plane.normal.norm_squared().sqrt()
                };
                (
                    [
                        plane.normal.x.clone(),
                        plane.normal.y.clone(),
                        plane.normal.z.clone(),
                    ],
                    reach,
                    height,
                )
            })
            .collect::<Vec<_>>();
        let n = rows.len();
        let mut best: Option<Real> = None;
        for a in 0..n {
            for b in a + 1..n {
                for c in b + 1..n {
                    for d in c + 1..n {
                        let chosen = [a, b, c, d];
                        let mut matrix = [
                            [Real::zero(), Real::zero(), Real::zero(), Real::zero()],
                            [Real::zero(), Real::zero(), Real::zero(), Real::zero()],
                            [Real::zero(), Real::zero(), Real::zero(), Real::zero()],
                            [Real::zero(), Real::zero(), Real::zero(), Real::zero()],
                        ];
                        let mut rhs = [Real::zero(), Real::zero(), Real::zero(), Real::zero()];
                        for (row, picked) in chosen.iter().enumerate() {
                            catallax_numbers::tick();
                            let (normal, reach, height) = &rows[*picked];
                            matrix[row] = [
                                normal[0].clone(),
                                normal[1].clone(),
                                normal[2].clone(),
                                reach.clone(),
                            ];
                            rhs[row] = height.clone();
                        }
                        let Some(solution) = solve4(matrix, rhs, dec)? else {
                            continue;
                        };
                        let [x, y, z, r] = solution;
                        if sign(&r, dec)? != Sign::Positive {
                            continue;
                        }
                        if let Some(old) = &best
                            && sign(&(&r - old), dec)? != Sign::Positive
                        {
                            continue;
                        }
                        let mut inside = true;
                        for (normal, reach, height) in &rows {
                            catallax_numbers::tick();
                            let sum = &(&normal[0] * &x) + &(&normal[1] * &y);
                            let point = &sum + &(&normal[2] * &z);
                            let slack = &(height - &point) - &(reach * &r);
                            if sign(&slack, dec)? == Sign::Negative {
                                inside = false;
                                break;
                            }
                        }
                        if inside {
                            best = Some(r);
                        }
                    }
                }
            }
        }
        Ok(best)
    }
    /// Erodes a convex polyhedron. Halfspace clearances are exact distances to its exterior.
    pub fn eroded(&self, distance: &Real, dec: &mut Decider) -> Result<Self, Refusal> {
        let faces = self
            .faces
            .iter()
            .map(|f| shifted(f, &(-distance), dec))
            .collect::<Result<_, _>>()?;
        Self::new(faces, dec)
    }

    /// Constructs a cavity when a minimum kept-plane clearance has a trimmed witness.
    /// A minimum-clearance projection cannot cross another kept halfspace: that
    /// neighbour would have smaller clearance. Only open halfspaces need testing.
    pub fn cavity(
        &self,
        open: &[bool],
        thickness: &Real,
        step: &StepId,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        if open.len() != self.faces.len() {
            return Err(bad("selection and face inventory differ"));
        }
        let witnesses = if open.iter().any(|v| *v) {
            self.vertices()
        } else {
            &[]
        };
        let mut faces = self.faces.clone();
        for (i, face) in self.faces.iter().enumerate() {
            if open[i] {
                continue;
            }
            let plane = &face.plane;
            for p in witnesses {
                let projection = p.plus(&plane.normal.scaled(
                    &(-p.minus(&plane.origin).dot(&plane.normal) / plane.normal.norm_squared()),
                ));
                for (j, trim) in self.faces.iter().enumerate() {
                    catallax_numbers::tick();
                    if !open[j] {
                        continue;
                    }
                    if sign(
                        &projection.minus(&trim.plane.origin).dot(&trim.plane.normal),
                        dec,
                    )? == Sign::Positive
                    {
                        return Err(bad(
                            "a kept-face projection leaves its closed trim; edge and vertex distance envelopes are required",
                        ));
                    }
                }
            }
            faces[i] = shifted(face, &(-thickness), dec)?;
            faces[i].origins = face
                .origins
                .iter()
                .map(|of| Origin {
                    step: step.clone(),
                    role: Role::Inner {
                        of: Box::new(of.clone()),
                    },
                })
                .collect();
        }
        Self::new(faces, dec)
    }

    /// A selected planar face's complete normal sweep, including its straight rims.
    pub fn face_sweep(
        &self,
        selected: usize,
        thickness: &Real,
        side: ThickenSide,
        step: &StepId,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        Self::new(self.sweep_faces(selected, thickness, side, step, dec)?, dec)
    }

    pub(crate) fn sharp_sweep(
        &self,
        selected: usize,
        thickness: &Real,
        side: ThickenSide,
        step: &StepId,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        let mut faces = self.sweep_faces(selected, thickness, side, step, dec)?;
        for face in &mut faces {
            let plane = &mut face.plane;
            for value in [
                &mut plane.origin.x,
                &mut plane.origin.y,
                &mut plane.origin.z,
                &mut plane.normal.x,
                &mut plane.normal.y,
                &mut plane.normal.z,
                &mut plane.ref_dir.x,
                &mut plane.ref_dir.y,
                &mut plane.ref_dir.z,
            ] {
                if value.rational_ref().is_none()
                    && let Some(q) = dec.rational_value(value)?
                {
                    *value = q.into();
                }
            }
        }
        Self::new(faces, dec)
    }

    pub(crate) fn sweep_faces(
        &self,
        selected: usize,
        thickness: &Real,
        side: ThickenSide,
        step: &StepId,
        dec: &mut Decider,
    ) -> Result<Vec<PlaneFace>, Refusal> {
        let face = &self.faces[selected];
        let base = &face.plane;
        let positive = matches!(side, ThickenSide::Front);
        let distance = if positive {
            thickness.clone()
        } else {
            -thickness
        };
        let mut far = shifted(face, &distance, dec)?;
        far.origins = face
            .origins
            .iter()
            .map(|of| Origin {
                step: step.clone(),
                role: Role::Offset {
                    of: Box::new(of.clone()),
                },
            })
            .collect();
        let mut start = face.clone();
        if positive {
            start.plane.normal = start.plane.normal.scaled(&Real::from_i64(-1));
        } else {
            far.plane.normal = far.plane.normal.scaled(&Real::from_i64(-1));
        }
        let mut faces = vec![start, far];
        for (i, neighbour) in self.faces.iter().enumerate() {
            if i == selected {
                continue;
            }
            let normal =
                neighbour.plane.normal.minus(&base.normal.scaled(
                    &(neighbour.plane.normal.dot(&base.normal) / base.normal.norm_squared()),
                ));
            let length = normal.norm_squared();
            if sign(&length, dec)? == Sign::Zero {
                continue;
            }
            let offset = neighbour
                .plane
                .origin
                .minus(&base.origin)
                .dot(&neighbour.plane.normal);
            let origin = base.origin.plus(&normal.scaled(&(offset / length)));
            let origins = match (face.origins.first(), neighbour.origins.first()) {
                (Some(a), Some(b)) => vec![Origin {
                    step: step.clone(),
                    role: Role::Rim {
                        edge: EdgeName::new(a.clone(), b.clone())
                            .map_err(|e| bad(&e.to_string()))?,
                    },
                }],
                _ => return Err(bad("a normal-sweep rim requires named input faces")),
            };
            faces.push(PlaneFace {
                plane: Plane {
                    origin,
                    normal,
                    ref_dir: base.normal.clone(),
                },
                origins,
            });
        }
        Ok(faces)
    }

    /// Proves a complete input vertex inventory lies in every oriented halfspace.
    pub fn contains_vertices(
        &self,
        vertices: &[Point3],
        dec: &mut Decider,
    ) -> Result<bool, Refusal> {
        for p in vertices {
            for f in &self.faces {
                if sign(&p.minus(&f.plane.origin).dot(&f.plane.normal), dec)? == Sign::Positive {
                    return Ok(false);
                }
            }
        }
        Ok(true)
    }

    /// Resolves final trimmed faces, including adjacency and unique-nearest filters.
    pub fn select(
        &self,
        references: &[catallax_recipe::FaceRef],
        dec: &mut Decider,
    ) -> Result<Vec<bool>, Refusal> {
        let mut selected = vec![false; self.faces.len()];
        for reference in references {
            let mut candidates = Vec::new();
            for (i, face) in self.faces.iter().enumerate() {
                if self.polygons[i].is_empty() || !reference.matches_origins(&face.origins) {
                    continue;
                }
                let adjacent = reference.touching.iter().all(|pattern| {
                    self.faces.iter().enumerate().any(|(j, other)| {
                        j != i
                            && other.origins.iter().any(|o| pattern.matches(o))
                            && self.polygons[i]
                                .iter()
                                .filter(|v| self.polygons[j].contains(v))
                                .count()
                                >= 2
                    })
                });
                if adjacent {
                    candidates.push(i);
                }
            }
            if candidates.is_empty() {
                return Err(Refusal::new(
                    "reference.lost-face",
                    format!("no input face resolves {reference:?}"),
                ));
            }
            if let Some(near) = &reference.near {
                let [x, y, z] = near.0.each_ref().map(|n| n.value().clone().into());
                let point = Point3::new(x, y, z);
                let mut best = candidates[0];
                let mut distance = self.face_distance_squared(best, &point, dec)?;
                let mut tie = false;
                for candidate in &candidates[1..] {
                    let d = self.face_distance_squared(*candidate, &point, dec)?;
                    match sign(&(&d - &distance), dec)? {
                        Sign::Negative => {
                            best = *candidate;
                            distance = d;
                            tie = false;
                        }
                        Sign::Zero => tie = true,
                        Sign::Positive => (),
                    }
                }
                if tie {
                    return Err(Refusal::new(
                        "reference.ambiguous-face",
                        "nearest trimmed faces are tied",
                    ));
                }
                candidates = vec![best];
            }
            for i in candidates {
                selected[i] = true;
            }
        }
        Ok(selected)
    }

    fn face_distance_squared(
        &self,
        face: usize,
        point: &Point3,
        dec: &mut Decider,
    ) -> Result<Real, Refusal> {
        let plane = &self.faces[face].plane;
        let height = point.minus(&plane.origin).dot(&plane.normal);
        let projection = point.plus(
            &plane
                .normal
                .scaled(&(-&height / plane.normal.norm_squared())),
        );
        let mut inside = true;
        for face in &self.faces {
            if sign(
                &projection.minus(&face.plane.origin).dot(&face.plane.normal),
                dec,
            )? == Sign::Positive
            {
                inside = false;
                break;
            }
        }
        if inside {
            return Ok(height.square() / plane.normal.norm_squared());
        }
        let polygon = &self.polygons[face];
        let mut best: Option<Real> = None;
        for i in 0..polygon.len() {
            let a = &self.vertices()[polygon[i]];
            let b = &self.vertices()[polygon[(i + 1) % polygon.len()]];
            let direction = b.minus(a);
            let t = point.minus(a).dot(&direction) / direction.norm_squared();
            let t = if sign(&t, dec)? == Sign::Negative {
                Real::zero()
            } else if sign(&(&t - &Real::one()), dec)? == Sign::Positive {
                Real::one()
            } else {
                t
            };
            let d = point.minus(&a.plus(&direction.scaled(&t))).norm_squared();
            if best
                .as_ref()
                .map(|old| sign(&(&d - old), dec).map(|s| s == Sign::Negative))
                .transpose()?
                .unwrap_or(true)
            {
                best = Some(d);
            }
        }
        best.ok_or_else(|| bad("a selected face has no regular polygon"))
    }
}

fn solve4(
    mut a: [[Real; 4]; 4],
    mut b: [Real; 4],
    dec: &mut Decider,
) -> Result<Option<[Real; 4]>, Refusal> {
    for col in 0..4 {
        let mut pivot = col;
        while pivot < 4 && sign(&a[pivot][col], dec)? == Sign::Zero {
            catallax_numbers::tick();
            pivot += 1;
        }
        if pivot == 4 {
            return Ok(None);
        }
        if pivot != col {
            a.swap(pivot, col);
            b.swap(pivot, col);
        }
        let lead = a[col][col].clone();
        for row in col + 1..4 {
            if sign(&a[row][col], dec)? == Sign::Zero {
                continue;
            }
            let factor = &a[row][col] / &lead;
            for k in col..4 {
                catallax_numbers::tick();
                let change = &factor * &a[col][k];
                a[row][k] = &a[row][k] - &change;
            }
            let change = &factor * &b[col];
            b[row] = &b[row] - &change;
        }
    }
    let mut solution = [Real::zero(), Real::zero(), Real::zero(), Real::zero()];
    for row in (0..4).rev() {
        let mut sum = b[row].clone();
        for k in row + 1..4 {
            let term = &a[row][k] * &solution[k];
            sum = &sum - &term;
        }
        solution[row] = &sum / &a[row][row];
    }
    Ok(Some(solution))
}
