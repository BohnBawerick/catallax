// SPDX-FileCopyrightText: Copyright (c) 2026 NVIDIA CORPORATION & AFFILIATES.
// SPDX-FileCopyrightText: Copyright (c) 2026 The solidcore contributors
// SPDX-License-Identifier: Apache-2.0
// Modified for Catallax: written for the B-spline surfaces and planes of
// `spline.rs`; statuses become skipped candidates, so a failed evaluation
// or drop never fails the intersection; contacts are told apart by distance
// only, without solidcore's interval identity certificate; plain binary64
// vectors replace solidcore's generic scalars.
// Adapted from solidcore
// `crates/solidcore-kernel/src/intersect/adv_surface_intersector/tangent_contacts.rs`,
// a Rust port of the SolidCraft SMLib fork's `sm_FindTangentContactPoints`,
// `tp_Evaluate`, `tp_Solve4` and `tp_Newton` in `SmAdvSurfaceIntersector.cpp`
// (tangency-labs/smlib c26edbc, fix WR-74). The pinned SMLib has no such
// search.
//! Isolated tangential contact points inside both surfaces (fix WR-74).
//!
//! `FindInteriorCurves` only traces crossing curves. It drops a leaf pair
//! whose normals are within 5 degrees at the guess, whose local
//! intersection finds nothing, or whose normals are within 2 degrees at the
//! solution, so a point where the surfaces only touch inside both patches
//! is never reported. Those pairs seed a Newton solve for a tangential
//! contact, the zeros of `S1 - S2` with parallel normals:
//!
//! ```text
//! F1 = (Sa - Sb).Sb_s      F2 = (Sa - Sb).Sb_t       (Sb(s,t) the foot of Sa(u,v))
//! F3 = Sa_u.(Sb_s x Sb_t)  F4 = Sa_v.(Sb_s x Sb_t)   (normals parallel)
//! ```
//!
//! with the exact Jacobian, from five seeds per pair and both surface
//! roles, kept to the seed patches. A root becomes a touching candidate
//! only when its gap is numerically zero, the normals agree to `1e-4`
//! radians and the point is on no curve found already. Poles, where the
//! system degenerates, are tested directly. Contacts of higher order (equal
//! curvature at the point) make the system singular and are not reached.
//!
//! Every candidate is a Newton root. None is chosen by a distance
//! threshold at sample points.

use crate::extent::Extent2;
use crate::global_solver::SolverOperation;
use crate::scalar::{BIG_DOUBLE, EFF_ZERO, EFF_ZERO_SQ, PI};
use crate::spline::BSplineSurface;
use crate::surface_curves::IntersectionCurve;
use crate::surface_eval::{evaluate, evaluate_normal, evaluate_point};
use crate::surface_intersector::Intersector;
use crate::vector::{Vector2, Vector3};

/// `std::min(a, b)`: `(b < a) ? b : a`.
fn cpp_min(a: f64, b: f64) -> f64 {
    if b < a { b } else { a }
}

/// `std::max(a, b)`: `(a < b) ? b : a`.
fn cpp_max(a: f64, b: f64) -> f64 {
    if a < b { b } else { a }
}

/// `SmTpEval`: the point and its first and second partials.
#[derive(Clone, Copy)]
struct Jet {
    p: Vector3,
    pu: Vector3,
    pv: Vector3,
    puu: Vector3,
    puv: Vector3,
    pvv: Vector3,
}

/// `tp_Evaluate`: `Evaluate(uv, 2, 2, TRUE, TRUE, TRUE, aD, FALSE)`.
fn jet(surface: &BSplineSurface, uv: Vector2) -> Option<Jet> {
    let cells = evaluate(surface, uv, 2, 2, [true, true], true, false, false).ok()?;
    // Cell `k * 3 + l` holds `S^(k,l)`.
    Some(Jet {
        p: *cells.first()?,
        pv: *cells.get(1)?,
        pvv: *cells.get(2)?,
        pu: *cells.get(3)?,
        puv: *cells.get(4)?,
        puu: *cells.get(6)?,
    })
}

/// The stationary parallel-normal system and its Jacobian.
fn stationary_system(a: Jet, b: Jet) -> ([f64; 4], [[f64; 4]; 4]) {
    let d = a.p - b.p;
    let m = b.pu.cross(b.pv);
    let ms = b.puu.cross(b.pv) + b.pu.cross(b.puv);
    let mt = b.puv.cross(b.pv) + b.pu.cross(b.pvv);
    let f = [d.dot(b.pu), d.dot(b.pv), a.pu.dot(m), a.pv.dot(m)];
    let j = [
        [
            a.pu.dot(b.pu),
            a.pv.dot(b.pu),
            -b.pu.dot(b.pu) + d.dot(b.puu),
            -b.pv.dot(b.pu) + d.dot(b.puv),
        ],
        [
            a.pu.dot(b.pv),
            a.pv.dot(b.pv),
            -b.pu.dot(b.pv) + d.dot(b.puv),
            -b.pv.dot(b.pv) + d.dot(b.pvv),
        ],
        [a.puu.dot(m), a.puv.dot(m), a.pu.dot(ms), a.pu.dot(mt)],
        [a.puv.dot(m), a.pvv.dot(m), a.pv.dot(ms), a.pv.dot(mt)],
    ];
    (f, j)
}

/// `tp_Solve4`: solves `a x = b` by Gaussian elimination with partial
/// pivoting. `None` when a pivot vanishes or the reduced diagonal is
/// numerically singular.
fn solve4(mut a: [[f64; 4]; 4], mut b: [f64; 4]) -> Option<[f64; 4]> {
    for k in 0..4 {
        let mut pivot = k;
        for i in k + 1..4 {
            if a[i][k].abs() > a[pivot][k].abs() {
                pivot = i;
            }
        }
        if a[pivot][k].abs() < 1.0e-300 {
            return None;
        }
        if pivot != k {
            a.swap(k, pivot);
            b.swap(k, pivot);
        }
        for i in k + 1..4 {
            let f = a[i][k] / a[k][k];
            for j in k..4 {
                catallax_numbers::tick();
                a[i][j] -= f * a[k][j];
            }
            b[i] -= f * b[k];
        }
    }
    let mut x = [0.0; 4];
    for i in (0..4).rev() {
        let mut s = b[i];
        for j in i + 1..4 {
            s -= a[i][j] * x[j];
        }
        x[i] = s / a[i][i];
    }
    let mut largest = 0.0;
    let mut smallest = BIG_DOUBLE;
    for i in 0..4 {
        let d = a[i][i].abs();
        largest = cpp_max(largest, d);
        smallest = cpp_min(smallest, d);
    }
    (smallest > 1.0e-13 * largest).then_some(x)
}

/// `seed` grown by half its size on each side.
fn grown(seed: Extent2) -> Extent2 {
    let grow = seed.size();
    Extent2::new(
        Vector2::new(seed.min.x - 0.5 * grow.x, seed.min.y - 0.5 * grow.y),
        Vector2::new(seed.max.x + 0.5 * grow.x, seed.max.y + 0.5 * grow.y),
    )
}

/// One surface of the solve: its net, its domain and its seed patch.
#[derive(Clone, Copy)]
struct Side<'a> {
    surface: &'a BSplineSurface,
    domain: Extent2,
    seed: Extent2,
}

/// `tp_Newton`: Newton iteration for a tangential contact of `a` (u, v)
/// and `b` (s, t). `None` when it did not converge, was singular, or left
/// the seed patches grown by half their size. Bounded loops, no recursion.
fn newton(a: Side<'_>, b: Side<'_>, uv_a: Vector2, uv_b: Vector2) -> Option<[Vector2; 2]> {
    let (near_a, near_b) = (grown(a.seed), grown(b.seed));
    let (size_a, size_b) = (a.domain.size(), b.domain.size());
    let sizes = [size_a.x, size_a.y, size_b.x, size_b.y];
    let max_step = sizes.map(|size| 0.25 * size);
    let mut par = [uv_a.x, uv_a.y, uv_b.x, uv_b.y];
    // A few Gauss-Newton projection steps first, so that (s, t) starts at
    // the foot of Sa(u, v).
    for _ in 0..8 {
        let ja = jet(a.surface, Vector2::new(par[0], par[1]))?;
        let jb = jet(b.surface, Vector2::new(par[2], par[3]))?;
        let d = ja.p - jb.p;
        let (a11, a12, a22) = (jb.pu.dot(jb.pu), jb.pu.dot(jb.pv), jb.pv.dot(jb.pv));
        let (r1, r2) = (d.dot(jb.pu), d.dot(jb.pv));
        let det = a11 * a22 - a12 * a12;
        if det.abs() < 1.0e-300 {
            break;
        }
        let ds = cpp_max(
            -max_step[2],
            cpp_min(max_step[2], (a22 * r1 - a12 * r2) / det),
        );
        let dt = cpp_max(
            -max_step[3],
            cpp_min(max_step[3], (-a12 * r1 + a11 * r2) / det),
        );
        let new = b.domain.clamp_point(Vector2::new(par[2] + ds, par[3] + dt));
        let moved = (new.x - par[2]).abs() / cpp_max(size_b.x, EFF_ZERO)
            + (new.y - par[3]).abs() / cpp_max(size_b.y, EFF_ZERO);
        par[2] = new.x;
        par[3] = new.y;
        if moved < 1.0e-12 {
            break;
        }
    }
    for _ in 0..25 {
        let ja = jet(a.surface, Vector2::new(par[0], par[1]))?;
        let jb = jet(b.surface, Vector2::new(par[2], par[3]))?;
        let (f, j) = stationary_system(ja, jb);
        let mut dx = solve4(j, f.map(|value| -value))?;
        let mut relative = 0.0;
        for i in 0..4 {
            dx[i] = cpp_max(-max_step[i], cpp_min(max_step[i], dx[i]));
            relative = cpp_max(relative, dx[i].abs() / cpp_max(sizes[i], EFF_ZERO));
        }
        let new_a = a
            .domain
            .clamp_point(Vector2::new(par[0] + dx[0], par[1] + dx[1]));
        let new_b = b
            .domain
            .clamp_point(Vector2::new(par[2] + dx[2], par[3] + dx[3]));
        par = [new_a.x, new_a.y, new_b.x, new_b.y];
        if relative < 1.0e-13 {
            return Some([new_a, new_b]);
        }
        if !near_a.contains_point(new_a, 0.0) || !near_b.contains_point(new_b, 0.0) {
            return None;
        }
    }
    None
}

/// The seed fractions of a patch.
const SEED_FRACTIONS: [[f64; 2]; 5] = [[0.5, 0.5], [0.2, 0.2], [0.8, 0.2], [0.2, 0.8], [0.8, 0.8]];

/// The state of one search.
struct Search<'a, 's> {
    intersector: &'a Intersector<'s>,
    /// The contacts accepted so far.
    contacts: Vec<Vector3>,
    /// The curves found before the search.
    found: usize,
    /// A true contact converges to a numerically zero gap.
    gap_tolerance: f64,
}

impl Search<'_, '_> {
    fn gap_ok(&self, gap: f64, p: Vector3) -> bool {
        let scale = 1.0 + p.x.abs() + p.y.abs() + p.z.abs();
        gap <= cpp_max(self.gap_tolerance, 1.0e-14 * scale)
    }

    /// Adds the candidate as a touching curve when its gap is numerically
    /// zero, the normals are parallel, it is on no curve found already and
    /// it is new.
    fn accept(&mut self, uv: [Vector2; 2], curves: &mut Vec<IntersectionCurve>) {
        let surfaces = self.intersector.surfaces;
        let (Ok(p1), Ok(p2)) = (
            evaluate_point(surfaces[0], uv[0]),
            evaluate_point(surfaces[1], uv[1]),
        ) else {
            return;
        };
        let gap = p1.distance(p2);
        let point = (p1 + p2) / 2.0;
        if !self.gap_ok(gap, point) {
            return;
        }
        let n1 = evaluate_normal(surfaces[0], uv[0], [true, true]);
        let n2 = evaluate_normal(surfaces[1], uv[1], [true, true]);
        if n1.length_squared() < EFF_ZERO_SQ || n2.length_squared() < EFF_ZERO_SQ {
            return;
        }
        let Ok(mut angle) = n1.angle_between(n2) else {
            return;
        };
        if angle > PI / 2.0 {
            angle = PI - angle;
        }
        if angle > 1.0e-4 {
            return;
        }
        // A failed test reads as "on a curve", as `IsPointOnCurve` does.
        if !matches!(
            self.intersector
                .is_point_on_curve(point, &curves[..self.found], None),
            Ok(false)
        ) {
            return;
        }
        let reach = 100.0 * self.intersector.approx_tolerance;
        if self.contacts.iter().any(|old| old.distance(point) < reach) {
            return;
        }
        if let Ok(touch) = IntersectionCurve::touching(point, uv, gap) {
            curves.push(touch);
            self.contacts.push(point);
        }
    }
}

/// `sm_FindTangentContactPoints`: finds the isolated tangential contact
/// points inside both surfaces of `intersector`, seeded by the parameter
/// domains of the leaf pairs that `FindInteriorCurves` could not trace, and
/// appends each to `curves` as a touching curve.
pub(crate) fn find_tangent_contact_points(
    intersector: &Intersector<'_>,
    seeds: &[[Extent2; 2]],
    curves: &mut Vec<IntersectionCurve>,
) {
    // A small nonzero gap at a parallel-normal point is a near miss or a
    // small loop of radius about sqrt(gap / curvature), which must not be
    // reported as a point. The gap limit keeps such loops below the
    // approximation tolerance.
    let mut search = Search {
        intersector,
        contacts: Vec::new(),
        found: curves.len(),
        gap_tolerance: 1.0e-7 * intersector.approx_tolerance,
    };
    let surfaces = intersector.surfaces;
    let domains = intersector.domains;
    // Poles: the system degenerates where a surface's partials vanish. A
    // collapsed domain side lying on the other surface with parallel
    // normals is a contact.
    for s in 0..2 {
        let other = 1 - s;
        for side in 0..4 {
            let [uv0, uv1, uv2] = [0.25, 0.5, 0.75].map(|f| match side {
                0 => domains[s].evaluate(f, 0.0),
                1 => domains[s].evaluate(f, 1.0),
                2 => domains[s].evaluate(0.0, f),
                _ => domains[s].evaluate(1.0, f),
            });
            let (Ok(p0), Ok(p1), Ok(p2)) = (
                evaluate_point(surfaces[s], uv0),
                evaluate_point(surfaces[s], uv1),
                evaluate_point(surfaces[s], uv2),
            ) else {
                continue;
            };
            if !search.gap_ok(p0.distance(p1), p1) || !search.gap_ok(p1.distance(p2), p1) {
                continue;
            }
            let Ok(drop) = crate::surface_drop::drop_point(
                surfaces[other],
                domains[other],
                p1,
                None,
                SolverOperation::Minimize,
            ) else {
                continue;
            };
            if !drop.success {
                continue;
            }
            let uv = if s == 0 {
                [uv1, drop.uv]
            } else {
                [drop.uv, uv1]
            };
            search.accept(uv, curves);
        }
    }
    let side = |s: usize, seed: Extent2| Side {
        surface: surfaces[s],
        domain: domains[s],
        seed,
    };
    for [first, second] in seeds {
        for fraction in SEED_FRACTIONS {
            // Seed on one patch and start the other at its centre.
            let forward = newton(
                side(0, *first),
                side(1, *second),
                first.evaluate(fraction[0], fraction[1]),
                second.evaluate(0.5, 0.5),
            );
            if let Some(uv) = forward {
                search.accept(uv, curves);
            }
            let backward = newton(
                side(1, *second),
                side(0, *first),
                second.evaluate(fraction[0], fraction[1]),
                first.evaluate(0.5, 0.5),
            );
            if let Some([uv2, uv1]) = backward {
                search.accept([uv1, uv2], curves);
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn solve4_solves_and_rejects_a_singular_system() {
        let a = [
            [4.0, 1.0, 0.0, 0.0],
            [1.0, 3.0, 1.0, 0.0],
            [0.0, 1.0, 2.0, 1.0],
            [0.0, 0.0, 1.0, 5.0],
        ];
        let x = solve4(a, [1.0, 2.0, 3.0, 4.0]).unwrap();
        for (row, b) in a.iter().zip([1.0, 2.0, 3.0, 4.0]) {
            let r: f64 = row.iter().zip(&x).map(|(a, x)| a * x).sum();
            assert!((r - b).abs() < 1e-12);
        }
        let mut singular = a;
        singular[3] = singular[2];
        assert!(solve4(singular, [1.0; 4]).is_none());
    }
}
