//! The reader's carriers in the forms an edit works with ([`geom`]).
//!
//! A plane, a line, a conic, a spline and what they sweep keep their own form.
//! Whatever else this reader has a point for, an offset, a composite or a copy
//! of one, is fitted once with cubics. So every kind that opens can be edited,
//! and no kind has a reading of its own here.

use super::super::edit::geom::{self as g, Bounds, Map, Node};
use super::*;

/// How far a fitted curve or surface may stray, in millimetres.
const FIT: f64 = 2e-6;
/// The share of the last fit's error that halving its pieces leaves at most, unless the
/// surface is torn.
const TORN: f64 = 0.6;
/// The most pieces of a fit in one direction.
const MOST: usize = 512;

fn framed(f: &Frame) -> g::Frame {
    g::Frame {
        o: f.o,
        x: f.x,
        y: f.y,
        z: f.z,
    }
}
/// The frame of two directions square to each other.
fn across(o: V3, x: V3, y: V3) -> Option<g::Frame> {
    g::Frame::new(o, cross(x, y), Some(x))
}
fn spline(strand: &Strand) -> g::Spline<3> {
    let (axis, controls) = (strand.net().axis(0), strand.net().controls());
    let spline = g::Spline {
        degree: axis.degree(),
        knots: axis.knots().to_vec(),
        controls: controls
            .iter()
            .map(|c| [c[0] / c[3], c[1] / c[3], c[2] / c[3]])
            .collect(),
        weights: Some(controls.iter().map(|c| c[3]).collect()),
        kept: Default::default(),
    };
    spline.ended()
}
impl Motion {
    /// The size it gives, and the turn, reflection and shift after that.
    fn parts(&self) -> (f64, Map) {
        let f = &self.frame;
        let sign = self.size.signum();
        let rows = std::array::from_fn(|i| [f.x[i], f.y[i], f.z[i]].map(|c| sign * c));
        (self.size.abs(), Map { rows, shift: f.o })
    }
}

/// A closed range cut into parts.
fn even([low, high]: [f64; 2], parts: usize) -> Vec<f64> {
    (0..=parts)
        .map(|k| low + (high - low) * k as f64 / parts as f64)
        .collect()
}

impl PlainCurve {
    /// Where the curve may change its law, over all that it has.
    fn breaks(&self) -> Option<Vec<f64>> {
        Some(match &self.form {
            CurveForm::Spline(strand) => {
                let [low, high] = strand.domain();
                let mut out = vec![low];
                out.extend(strand.breaks());
                out.push(high);
                out
            }
            CurveForm::Conic(_, Conic::Ellipse(_)) => {
                even([0.0, std::f64::consts::TAU / self.rate], 8)
            }
            CurveForm::Moved(curve, _) | CurveForm::Offset(curve, ..) => curve.breaks()?,
            CurveForm::Pieces(parts) => {
                let mut out = vec![0.0];
                for (curve, on) in parts {
                    let [low, high] = on.span();
                    let turn = curve.period();
                    let mut own: Vec<f64> = match curve.breaks() {
                        Some(own) => (-1..=1)
                            .flat_map(|k| {
                                let shift = turn.map_or(0.0, |turn| f64::from(k) * turn);
                                own.iter().map(move |t| t + shift).collect::<Vec<_>>()
                            })
                            .filter(|t| *t > low && *t < high)
                            .collect(),
                        None => Vec::new(),
                    };
                    own.push(on.run[1]);
                    out.extend(own.into_iter().map(|t| on.whole(t)));
                }
                out.sort_by(f64::total_cmp);
                let width = out[out.len() - 1];
                out.dedup_by(|b, a| *b - *a <= 1e-12 * width);
                out
            }
            CurveForm::Line(..) | CurveForm::Conic(..) => {
                return None;
            }
        })
    }

    /// The curve at the reader's parameter, which runs the same way.
    pub(in crate::tolerant) fn carried(&self, meter: &mut Meter) -> Option<g::Curve> {
        Some(match &self.form {
            CurveForm::Line(o, d) => g::Curve::Line { o: *o, d: *d },
            // An axis of a negative length runs the other way.
            CurveForm::Conic(f, conic) => {
                let turned =
                    |a: f64, b: f64| across(f.o, scale(f.x, a.signum()), scale(f.y, b.signum()));
                match *conic {
                    Conic::Ellipse([a, b]) => g::Curve::Ellipse {
                        f: turned(a, b)?,
                        a: a.abs(),
                        b: b.abs(),
                    },
                    Conic::Hyperbola([a, b]) => g::Curve::Hyperbola {
                        f: turned(a, b)?,
                        a: a.abs(),
                        b: b.abs(),
                    },
                    Conic::Parabola(focal) => g::Curve::Parabola {
                        f: turned(focal, 1.0)?,
                        focal: focal.abs(),
                    },
                }
            }
            CurveForm::Spline(strand) => g::Curve::Spline(spline(strand)),
            CurveForm::Moved(curve, motion) => {
                let (size, map) = motion.parts();
                map.curve(&curve.carried(meter)?.scaled(size))
            }
            CurveForm::Offset(curve, reference, distance) => match curve.carried(meter)? {
                g::Curve::Line { o, d } => {
                    let aside = unit(cross(d, *reference))?;
                    g::Curve::Line {
                        o: add(o, scale(aside, *distance)),
                        d,
                    }
                }
                _ => self.fitted(meter)?,
            },
            CurveForm::Pieces(_) => self.fitted(meter)?,
        })
    }

    /// Whether the carried curve is a fit.
    pub(in crate::tolerant) fn is_fitted(&self) -> bool {
        match &self.form {
            CurveForm::Moved(curve, _) => curve.is_fitted(),
            CurveForm::Offset(..) | CurveForm::Pieces(_) => true,
            _ => false,
        }
    }

    /// A cubic through points of the curve, with more of them until it keeps to
    /// the curve. `None` where the curve has no ends.
    fn fitted(&self, meter: &mut Meter) -> Option<g::Curve> {
        let mut at = self.breaks()?;
        let [low, high] = [at[0], at[at.len() - 1]];
        // The tangent on either side of a break, where a corner may stand.
        let step = 1e-9 * (high - low);
        while at.len() <= MOST {
            let nodes: Vec<Node<3>> = at
                .iter()
                .map(|&t| {
                    let slope =
                        |t: f64, meter: &mut Meter| self.evaluate(t.clamp(low, high), meter)[1];
                    let d = [slope(t - step, meter), slope(t + step, meter)];
                    Node {
                        t,
                        p: self.evaluate(t, meter)[0],
                        d,
                    }
                })
                .collect();
            let fit = g::Curve::Spline(g::Spline::hermite(&nodes));
            let mut more = Vec::with_capacity(at.len());
            for pair in at.windows(2) {
                more.push(pair[0]);
                let off = [0.25, 0.5, 0.75].into_iter().any(|s| {
                    let t = pair[0] + s * (pair[1] - pair[0]);
                    let gap = norm(sub(fit.point(t), self.evaluate(t, meter)[0]));
                    gap.is_nan() || gap > FIT
                });
                if off {
                    more.push(0.5 * (pair[0] + pair[1]));
                }
            }
            more.push(high);
            if more.len() == at.len() {
                return Some(fit);
            }
            at = more;
        }
        None
    }

    /// The parameters of a carried curve that a place can reach.
    fn reach(&self, curve: &g::Curve, place: &Bounds) -> [f64; 2] {
        let far = place
            .corners()
            .iter()
            .map(|c| norm(sub(*c, curve.point(0.0))))
            .fold(0.0, f64::max);
        match curve {
            g::Curve::Spline(s) => s.domain(),
            // The carried curve counts radians.
            g::Curve::Ellipse { .. } => self.limits().map_or([0.0, std::f64::consts::TAU], |run| {
                run.map(|t| t * self.rate)
            }),
            g::Curve::Line { d, .. } => [-1.0, 1.0].map(|s| s * far / norm(*d)),
            g::Curve::Hyperbola { a, b, .. } => {
                let t = libm::asinh(far / a.min(*b)) + 1.0;
                [-t, t]
            }
            g::Curve::Parabola { focal, .. } => {
                let t = (far / focal).sqrt() + 1.0;
                [-t, t]
            }
        }
    }
}

impl PlainSurface {
    /// The surface's normal as the file means it, and where on the surface the
    /// point nearest another is.
    pub(in crate::tolerant) fn outward(&self, p: V3, meter: &mut Meter) -> Option<(V3, V3)> {
        let uv = self.project(p, None, meter).uv;
        let [point, along, over] = self.evaluate(uv, meter);
        let normal = unit(cross(along, over))?;
        Some((
            point,
            if self.back {
                scale(normal, -1.0)
            } else {
                normal
            },
        ))
    }

    /// How far the carried surface may be from this one, in millimetres.
    pub(in crate::tolerant) fn strays(&self) -> f64 {
        if self.is_fitted() { FIT } else { 0.0 }
    }

    /// Whether the carried surface can be a fit.
    pub(in crate::tolerant) fn is_fitted(&self) -> bool {
        match &self.form {
            SurfaceForm::Moved(surface, _) => surface.is_fitted(),
            SurfaceForm::Extrusion(curve, _) | SurfaceForm::Revolution(curve, ..) => {
                curve.is_fitted()
            }
            SurfaceForm::Offset(..) | SurfaceForm::Patches(_) => true,
            _ => false,
        }
    }

    /// A point of the surface away from its poles and limits.
    pub(in crate::tolerant) fn somewhere(&self, meter: &mut Meter) -> V3 {
        let (limits, periods) = (self.limits(), self.periods());
        let uv = std::array::from_fn(|axis| {
            let [low, high] = limits[axis]
                .or(periods[axis].map(|turn| [0.0, turn]))
                .unwrap_or([0.0, 1.0]);
            low + 0.62 * (high - low)
        });
        self.evaluate(uv, meter)[0]
    }

    /// The surface, wide enough for a place. Its normal may be either way.
    pub(in crate::tolerant) fn carried(
        &self,
        place: &Bounds,
        meter: &mut Meter,
    ) -> Option<g::Surface> {
        self.carried_over(place, None, meter)
    }

    /// The same, and of one that has to be fitted only what some loops on it go round.
    /// An offset of a surface that comes to a point is torn there, and no cubic keeps to
    /// it. A face may well end before that.
    pub(in crate::tolerant) fn carried_over(
        &self,
        place: &Bounds,
        loops: Option<&[Vec<V3>]>,
        meter: &mut Meter,
    ) -> Option<g::Surface> {
        Some(match &self.form {
            SurfaceForm::Round(f, Round::Plane) => g::Surface::Plane(framed(f)),
            SurfaceForm::Round(f, Round::Cylinder(r)) => g::Surface::Cylinder {
                f: framed(f),
                r: r.abs(),
            },
            SurfaceForm::Round(f, Round::Cone { r, slope }) => {
                if slope.abs() < 1e-14 {
                    g::Surface::Cylinder {
                        f: framed(f),
                        r: r.abs(),
                    }
                } else {
                    g::Surface::Cone {
                        f: framed(f),
                        r: *r,
                        slope: *slope,
                    }
                }
            }
            SurfaceForm::Round(f, Round::Sphere(r)) => g::Surface::Sphere {
                f: framed(f),
                r: r.abs(),
            },
            SurfaceForm::Round(f, Round::Torus { major, minor, tube }) => {
                let f = framed(f);
                let part = match tube {
                    Tube::Whole => RingPart::Whole,
                    Tube::Outer => RingPart::Outer,
                    Tube::Inner => RingPart::Inner,
                };
                // A tube set off past its middle goes on as one on the other side.
                let minor = &minor.abs();
                if *minor < 1e-9 {
                    return None;
                }
                match rules::ring_tube([*major, *minor], part) {
                    None => g::Surface::Torus {
                        f,
                        major: *major,
                        minor: *minor,
                    },
                    // One part of a ring that crosses its axis.
                    Some(range) => g::Surface::Revolution {
                        curve: g::Profile::from(g::Curve::circle(
                            across(g::along(f.o, f.x, *major), f.x, f.z)?,
                            *minor,
                        )),
                        f,
                        range,
                    },
                }
            }
            SurfaceForm::Extrusion(curve, d) => {
                let profile = curve.carried(meter)?;
                swept(&profile, unit(*d)?, curve.reach(&profile, place), place)?
            }
            // The reader has no surface of this kind.
            SurfaceForm::Round(_, Round::EllipticCylinder(_)) => return None,
            SurfaceForm::Revolution(curve, about) => {
                let f = g::Frame::new(about.o, about.z, None)?;
                let profile = curve.carried(meter)?;
                let simple = match &profile {
                    g::Curve::Line { o, d } => turned_line(&f, *o, *d),
                    g::Curve::Ellipse { f: round, .. } => {
                        profile.radius().and_then(|r| turned_circle(&f, round, r))
                    }
                    _ => None,
                };
                simple.unwrap_or_else(|| g::Surface::Revolution {
                    range: curve.reach(&profile, place),
                    curve: g::Profile::from(profile),
                    f,
                })
            }
            SurfaceForm::Spline(net) => {
                let ([u, v], controls) = ([net.axis(0), net.axis(1)], net.controls());
                let rows = |pick: &dyn Fn(&[f64; 4]) -> V3| -> Vec<Vec<V3>> {
                    let row = |row: &[[f64; 4]]| row.iter().map(pick).collect();
                    controls.chunks(v.count()).map(row).collect()
                };
                let patch = g::Patch {
                    degree: [u.degree(), v.degree()],
                    knots: [u.knots().to_vec(), v.knots().to_vec()],
                    controls: rows(&|c| [c[0] / c[3], c[1] / c[3], c[2] / c[3]]),
                    weights: Some(
                        controls
                            .chunks(v.count())
                            .map(|row| row.iter().map(|c| c[3]).collect())
                            .collect(),
                    ),
                    samples: Default::default(),
                };
                g::Surface::Patch(patch.ended())
            }
            SurfaceForm::Moved(surface, motion) => {
                let (size, map) = motion.parts();
                // The place as it was before the motion.
                let mut own = Bounds::EMPTY;
                for corner in place.corners() {
                    own.take(motion.back(corner));
                }
                let back = |row: &Vec<V3>| row.iter().map(|p| motion.back(*p)).collect();
                let loops: Option<Vec<Vec<V3>>> =
                    loops.map(|loops| loops.iter().map(back).collect());
                let inside = surface.carried_over(&own, loops.as_deref(), meter)?;
                map.surface(&inside.scaled(size)).0
            }
            SurfaceForm::Offset(surface, distance) => {
                let inside = surface.carried(&place.grown(distance.abs()), meter)?;
                match self.offset_alike(surface, &inside, *distance, meter) {
                    Some(offset) => offset,
                    None => self.fitted(place, loops, meter)?,
                }
            }
            SurfaceForm::Patches(_) => self.fitted(place, loops, meter)?,
        })
    }

    /// An offset that is a surface of the same kind.
    fn offset_alike(
        &self,
        parent: &Self,
        surface: &g::Surface,
        distance: f64,
        meter: &mut Meter,
    ) -> Option<g::Surface> {
        // The distance along the carried surface's own normal.
        let p = parent.somewhere(meter);
        let uv = parent.project(p, None, meter).uv;
        let [_, along, over] = parent.evaluate(uv, meter);
        let by = distance * dot(cross(along, over), surface.foot(p, None).normal).signum();
        Some(match surface {
            g::Surface::Plane(f) => g::Surface::Plane(g::Frame {
                o: g::along(f.o, f.z, by),
                ..*f
            }),
            g::Surface::Cylinder { f, r } if r + by > 0.0 => {
                g::Surface::Cylinder { f: *f, r: r + by }
            }
            g::Surface::Cone { f, r, slope } => g::Surface::Cone {
                f: *f,
                r: r + by * slope.hypot(1.0),
                slope: *slope,
            },
            g::Surface::Sphere { f, r } if r + by > 0.0 => g::Surface::Sphere { f: *f, r: r + by },
            g::Surface::Torus { f, major, minor } if minor + by > 0.0 && minor + by < *major => {
                g::Surface::Torus {
                    f: *f,
                    major: *major,
                    minor: minor + by,
                }
            }
            _ => return None,
        })
    }

    /// The parameters of the nearest point. That of an offset is on one normal with that of
    /// the surface it is offset from, which is far easier to find.
    fn foot_of(&self, p: V3, meter: &mut Meter) -> [f64; 2] {
        match &self.form {
            SurfaceForm::Moved(surface, motion) => surface.foot_of(motion.back(p), meter),
            SurfaceForm::Offset(surface, _) => surface.foot_of(p, meter),
            _ => self.project(p, None, meter).uv,
        }
    }

    /// Where the surface may change its law in each parameter, over what it
    /// has or a place needs.
    fn cells(&self, place: &Bounds, meter: &mut Meter) -> Option<[Vec<f64>; 2]> {
        let whole = |surface: &Self| -> [Option<Vec<f64>>; 2] {
            match &surface.form {
                SurfaceForm::Extrusion(curve, _) => [curve.breaks(), None],
                SurfaceForm::Revolution(curve, ..) => [None, curve.breaks()],
                SurfaceForm::Spline(net) => [0, 1].map(|i| {
                    let [low, high] = net.axis(i).domain();
                    let mut out = net.breaks(i);
                    out.insert(0, low);
                    out.push(high);
                    Some(out)
                }),
                SurfaceForm::Patches(_) => surface
                    .limits()
                    .map(|limits| limits.map(|ends| even(ends, (ends[1] - ends[0]) as usize))),
                _ => [None, None],
            }
        };
        let mut inside = self;
        while let SurfaceForm::Moved(surface, _) | SurfaceForm::Offset(surface, _) = &inside.form {
            inside = surface;
        }
        let known = whole(inside);
        let (limits, periods) = (self.limits(), self.periods());
        // The corners of a place are far from the surface, and the nearest point to one is
        // dear to find. Only a parameter that goes on for ever ends where they are.
        let mut near: Option<Vec<[f64; 2]>> = None;
        let mut out = [Vec::new(), Vec::new()];
        for (axis, cells) in out.iter_mut().enumerate() {
            *cells = match (&known[axis], limits[axis], periods[axis]) {
                (Some(known), ..) => known.clone(),
                (None, Some(ends), _) => even(ends, 4),
                (None, None, Some(turn)) => even([0.0, turn], 8),
                (None, None, None) => {
                    let near = near.get_or_insert_with(|| {
                        let corners = place.corners().into_iter();
                        corners.map(|c| self.foot_of(c, meter)).collect()
                    });
                    let ends = near.iter().map(|uv| uv[axis]);
                    let low = ends.clone().fold(f64::INFINITY, f64::min);
                    let high = ends.fold(f64::NEG_INFINITY, f64::max);
                    (high > low).then(|| even([low, high], 2))?
                }
            };
        }
        Some(out)
    }

    /// What of the cells some loops bound, and a little more. `None` where that leaves
    /// nothing out, or where they do not bound the face on every side.
    fn round(
        &self,
        loops: &[Vec<V3>],
        cells: [Vec<f64>; 2],
        meter: &mut Meter,
    ) -> Option<[Vec<f64>; 2]> {
        let ends = [0, 1].map(|i| [cells[i][0], cells[i][cells[i].len() - 1]]);
        let long = |[low, high]: [f64; 2]| high - low;
        // Whether the two sides at the ends of a parameter are one line.
        let closes = [0, 1].map(|i| {
            let j = 1 - i;
            [0.2, 0.5, 0.8].iter().all(|s| {
                let at = |end: usize| {
                    let mut uv = [0.0; 2];
                    (uv[i], uv[j]) = (ends[i][end], ends[j][0] + s * long(ends[j]));
                    uv
                };
                let [a, b] = [0, 1].map(|end| self.evaluate(at(end), meter)[0]);
                norm(sub(a, b)) < 1e-6
            })
        });
        let mut wide = [[f64::INFINITY, f64::NEG_INFINITY]; 2];
        let mut wound = [0.0; 2];
        for row in loops {
            let mut last: Option<[f64; 2]> = None;
            for p in row.iter().chain(row.first()) {
                let uv = self.project(*p, last, meter).uv;
                for i in 0..2 {
                    wide[i] = [wide[i][0].min(uv[i]), wide[i][1].max(uv[i])];
                    let turns = last.map_or(0.0, |last| (uv[i] - last[i]) / long(ends[i]));
                    wound[i] += turns - turns.round();
                }
                last = Some(uv);
            }
        }
        // A face between two loops that go round is between them. With one of them alone
        // it goes on.
        if (0..2).any(|i| closes[i] && wound[i].abs() > 0.5) {
            return None;
        }
        if wide.iter().flatten().any(|x| !x.is_finite()) {
            return None;
        }
        let mut less = false;
        let out = [0, 1].map(|i| {
            let more = 1e-3 * long(wide[i]);
            let [low, high] = [
                (wide[i][0] - more).max(ends[i][0]),
                (wide[i][1] + more).min(ends[i][1]),
            ];
            less |= high - low < (1.0 - 1e-6) * long(ends[i]);
            let inner = cells[i].iter().copied().filter(|x| *x > low && *x < high);
            std::iter::once(low).chain(inner).chain([high]).collect()
        });
        less.then_some(out)
    }

    /// Bicubic pieces through points of the surface, with more of them until
    /// they keep to it. Neighbours share the points of the side between them.
    fn fitted(
        &self,
        place: &Bounds,
        loops: Option<&[Vec<V3>]>,
        meter: &mut Meter,
    ) -> Option<g::Surface> {
        let [mut us, mut vs] = self.cells(place, meter)?;
        if let Some(loops) = loops {
            [us, vs] = self.round(loops, [us, vs], meter)?;
        }
        // How far the last fit was off, and how often halving hardly helped.
        let (mut before, mut stuck) = (f64::INFINITY, 0);
        // The controls of the cubic through four even points.
        let cubic = |p: [V3; 4]| -> [V3; 4] {
            let mix = |w: [f64; 4]| {
                std::array::from_fn(|i| (0..4).map(|k| w[k] * p[k][i]).sum::<f64>() / 6.0)
            };
            [
                p[0],
                mix([-5.0, 18.0, -9.0, 2.0]),
                mix([2.0, -9.0, 18.0, -5.0]),
                p[3],
            ]
        };
        while us.len() <= MOST && vs.len() <= MOST && us.len() * vs.len() <= 1 << 14 {
            let thirds = |at: &[f64]| -> Vec<f64> {
                let mut out: Vec<f64> = at
                    .windows(2)
                    .flat_map(|w| (0..3).map(|k| w[0] + (w[1] - w[0]) * f64::from(k) / 3.0))
                    .collect();
                out.push(at[at.len() - 1]);
                out
            };
            let (across, along) = (thirds(&us), thirds(&vs));
            let points: Vec<Vec<V3>> = across
                .iter()
                .map(|u| {
                    along
                        .iter()
                        .map(|v| self.evaluate([*u, *v], meter)[0])
                        .collect()
                })
                .collect();
            if points.iter().flatten().flatten().any(|x| !x.is_finite()) {
                return None;
            }
            // Along each row, then down each column.
            let mut controls = points;
            for row in &mut controls {
                for k in (0..row.len() - 1).step_by(3) {
                    let own = cubic([row[k], row[k + 1], row[k + 2], row[k + 3]]);
                    row[k..k + 4].copy_from_slice(&own);
                }
            }
            for j in 0..along.len() {
                for k in (0..across.len() - 1).step_by(3) {
                    let own = cubic(std::array::from_fn(|i| controls[k + i][j]));
                    for (i, c) in own.into_iter().enumerate() {
                        controls[k + i][j] = c;
                    }
                }
            }
            let knots = |at: &[f64]| -> Vec<f64> {
                let mut out = vec![at[0]];
                out.extend(at.iter().flat_map(|t| [*t; 3]));
                out.push(at[at.len() - 1]);
                out
            };
            let fit = g::Patch {
                degree: [3, 3],
                knots: [knots(&us), knots(&vs)],
                controls,
                weights: None,
                samples: Default::default(),
            };
            // Between the points along one parameter, on the points of the
            // other: that parameter's own error.
            let mut split = [vec![false; us.len() - 1], vec![false; vs.len() - 1]];
            let mut most = 0.0f64;
            for (i, u) in us.windows(2).enumerate() {
                for (j, v) in vs.windows(2).enumerate() {
                    for (a, b) in [
                        (1, 1),
                        (1, 3),
                        (1, 5),
                        (3, 1),
                        (3, 3),
                        (3, 5),
                        (5, 1),
                        (5, 3),
                        (5, 5),
                    ] {
                        let at = |w: &[f64], k: i32| w[0] + (w[1] - w[0]) * f64::from(k) / 6.0;
                        for (axis, uv) in
                            [(0, [at(u, a), at(v, b - 1)]), (1, [at(u, a - 1), at(v, b)])]
                        {
                            let gap = norm(sub(fit.at(uv).0, self.evaluate(uv, meter)[0]));
                            split[axis][[i, j][axis]] |= gap.is_nan() || gap > 0.5 * FIT;
                            most = most.max(gap);
                        }
                    }
                }
            }
            if split.iter().flatten().all(|split| !split) {
                return Some(g::Surface::Patch(fit));
            }
            // A cubic over half a piece is sixteen times closer, and even at a corner
            // twice. Where it is neither, the surface is torn and no fit gets there.
            stuck = if most > TORN * before { stuck + 1 } else { 0 };
            if stuck == 3 {
                return None;
            }
            before = most;
            for (cells, split) in [&mut us, &mut vs].into_iter().zip(split) {
                let mut more = Vec::with_capacity(cells.len());
                for (pair, split) in cells.windows(2).zip(split) {
                    more.push(pair[0]);
                    if split {
                        more.push(0.5 * (pair[0] + pair[1]));
                    }
                }
                more.push(cells[cells.len() - 1]);
                *cells = more;
            }
        }
        None
    }
}

/// A profile swept along a direction, over a place.
fn swept(profile: &g::Curve, d: V3, run: [f64; 2], place: &Bounds) -> Option<g::Surface> {
    if let g::Curve::Line { o, d: along } = profile {
        return Some(g::Surface::Plane(g::Frame::new(
            *o,
            cross(*along, d),
            Some(*along),
        )?));
    }
    if let (g::Curve::Ellipse { f, a, .. }, Some(_)) = (profile, profile.radius())
        && norm(cross(f.z, d)) < 1e-12
    {
        return Some(g::Surface::Cylinder {
            f: g::Frame::new(f.o, d, Some(f.x))?,
            r: *a,
        });
    }
    let g::Spline {
        degree,
        knots,
        controls,
        weights,
        ..
    } = profile.as_spline(run)?;
    // From the profile to the ends of the place, whichever way they are.
    let heights = place.corners().into_iter().flat_map(|corner| {
        controls
            .iter()
            .map(move |c| dot(sub(corner, *c), d))
            .collect::<Vec<_>>()
    });
    let mut reach = [f64::INFINITY, f64::NEG_INFINITY];
    for h in heights {
        reach = [reach[0].min(h), reach[1].max(h)];
    }
    let [low, high] = reach;
    (high > low).then(|| {
        g::Surface::Patch(g::Patch {
            degree: [degree, 1],
            knots: [knots, vec![low, low, high, high]],
            controls: controls
                .iter()
                .map(|c| vec![g::along(*c, d, low), g::along(*c, d, high)])
                .collect(),
            weights: weights.map(|w| w.iter().map(|w| vec![*w, *w]).collect()),
            samples: Default::default(),
        })
    })
}

/// A line turned about an axis it is in one plane with: a plane, a cylinder or
/// a cone.
fn turned_line(f: &g::Frame, o: V3, d: V3) -> Option<g::Surface> {
    let d = unit(d)?;
    let (p, q) = (f.local(o), f.local(add(f.o, d)));
    let flat = libm::hypot(q[0], q[1]);
    if flat < 1e-12 {
        return Some(g::Surface::Cylinder {
            f: *f,
            r: libm::hypot(p[0], p[1]),
        });
    }
    // How far the line passes the axis.
    if (p[0] * q[1] - p[1] * q[0]).abs() / flat > 1e-9 {
        return None;
    }
    if q[2].abs() < 1e-12 {
        return Some(g::Surface::Plane(g::Frame {
            o: g::along(f.o, f.z, p[2]),
            ..*f
        }));
    }
    let slope = flat / q[2];
    let out = (p[0] * q[0] + p[1] * q[1]) / flat;
    Some(g::Surface::Cone {
        f: *f,
        r: out - slope * p[2],
        slope,
    })
}

/// A circle turned about an axis in its plane: a ball where the axis goes
/// through its centre, and a ring where it does not meet it. `None` for one the
/// axis cuts elsewhere.
fn turned_circle(f: &g::Frame, round: &g::Frame, r: f64) -> Option<g::Surface> {
    let c = f.local(round.o);
    let major = libm::hypot(c[0], c[1]);
    let across = round.z;
    let off = [dot(across, f.z), dot(across, g::sub(round.o, f.o)) / r];
    if off.iter().any(|x| x.abs() > 1e-9) {
        return None;
    }
    let o = g::along(f.o, f.z, c[2]);
    if major <= 1e-9 * r {
        return Some(g::Surface::Sphere {
            f: g::Frame { o, ..*f },
            r,
        });
    }
    (major > r * (1.0 + 1e-6)).then_some(g::Surface::Torus {
        f: g::Frame { o, ..*f },
        major,
        minor: r,
    })
}
