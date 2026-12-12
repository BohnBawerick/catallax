//! Rectangular Hermite fits with shared jets and local certificates. A split
//! changes only the crossed strips. The other rectangles keep their exact
//! controls, so their certificates do not have to run again.

use super::*;
use catallax_trace::surface_eval::evaluate_simple;
use catallax_trace::vector::Vector3;
use std::collections::btree_map::Entry;
use std::collections::{BTreeMap, BTreeSet};

mod kinks;

type Bounds = [[Rational; 2]; 2];
type Jet = [RationalPoint; 4];
const PROBES: [f64; 3] = [0.125, 0.5, 0.875];

fn approximation(
    source: &RationalSplineSurface,
    dec: &mut Decider,
) -> Result<trace::BSplineSurface, Refusal> {
    let mut controls = reserve(source.controls().len(), dec)?;
    for (p, w) in source.controls().iter().zip(source.weights()) {
        dec.charge_work(4)?;
        let w = w.to_f64_nearest();
        let [x, y, z] = p.each_ref().map(Rational::to_f64_nearest);
        controls.push(trace::ControlPoint {
            coordinates: [x * w, y * w, z * w, w],
        });
    }
    trace::BSplineSurface::new(
        source.degrees(),
        source
            .knots()
            .map(|k| k.iter().map(Rational::to_f64_nearest).collect()),
        source.control_count(),
        controls,
    )
    .map_err(|e| failure(format!("offset has no binary64 source spline: {e:?}")))
}

fn offset_jet(
    source: &trace::BSplineSurface,
    uv: Vector2,
    sides: [bool; 2],
    d: f64,
) -> Result<[Vector3; 4], Refusal> {
    let jet = evaluate_simple(source, uv, 3, 3, sides, true)
        .map_err(|e| failure(format!("offset source derivatives: {e:?}")))?;
    // evaluate_simple stores each derivative row with stride hv + 1.
    let at = |u: usize, v: usize| jet[4 * u + v];
    let (p, pu, pv, puu, puv, pvv) = (at(0, 0), at(1, 0), at(0, 1), at(2, 0), at(1, 1), at(0, 2));
    let raw = pu.cross(pv);
    let raw_u = puu.cross(pv) + pu.cross(puv);
    let raw_v = puv.cross(pv) + pu.cross(pvv);
    let raw_uv = at(2, 1).cross(pv) + puu.cross(pvv) + pu.cross(at(1, 2));
    let l = raw.length();
    if !l.is_finite() || l <= 0.0 {
        return Err(failure("adaptive offset source normal is unresolved"));
    }
    let n = raw / l;
    let lu = n.dot(raw_u);
    let lv = n.dot(raw_v);
    let nu = (raw_u - n * lu) / l;
    let nv = (raw_v - n * lv) / l;
    let luv = nv.dot(raw_u) + n.dot(raw_uv);
    let nuv = (raw_uv - n * luv - nu * lv - nv * lu) / l;
    Ok([
        p + n * d,
        (pu + nu * d) / 3.0,
        (pv + nv * d) / 3.0,
        (puv + nuv * d) / 9.0,
    ])
}

fn control(
    jet: &Jet,
    u: &Rational,
    v: &Rational,
    dec: &mut Decider,
) -> Result<RationalPoint, Refusal> {
    let [p, a, b, c] = jet;
    let uv = dec.exact_mul(u, v)?;
    let mut point = [(); 3].map(|_| Rational::zero());
    for (i, coord) in point.iter_mut().enumerate() {
        let du = dec.exact_mul(&a[i], u)?;
        let dv = dec.exact_mul(&b[i], v)?;
        let mixed = dec.exact_mul(&c[i], &uv)?;
        let near = dec.exact_add(&p[i], &du)?;
        let far = dec.exact_add(&dv, &mixed)?;
        *coord = dec.exact_add(&near, &far)?;
    }
    Ok(point)
}

fn cubic([a, b, c, d]: [Vector3; 4], t: f64) -> Vector3 {
    let lerp = |a, b| -> Vector3 { a + (b - a) * t };
    let [a, b, c] = [lerp(a, b), lerp(b, c), lerp(c, d)];
    lerp(lerp(a, b), lerp(b, c))
}

fn split(span: &OffsetInterval, dec: &mut Decider) -> Result<[OffsetInterval; 2], Refusal> {
    let [lo, hi] = &span.bounds;
    let mid = decimal_between(lo, hi, dec)?;
    Ok(
        [[lo.clone(), mid.clone()], [mid, hi.clone()]].map(|bounds| OffsetInterval {
            source_span: span.source_span,
            bounds,
        }),
    )
}

struct Fit<'a> {
    source: &'a BSplineSurface,
    approx: trace::BSplineSurface,
    distance: &'a Rational,
    target: Rational,
    jets: BTreeMap<[Rational; 2], Jet>,
    proved: BTreeMap<Bounds, Rational>,
    joins: [BTreeSet<Rational>; 2],
    distance64: f64,
    target64: f64,
    digits: u32,
}

impl Fit<'_> {
    fn jet(&mut self, key: [Rational; 2], dec: &mut Decider) -> Result<&Jet, Refusal> {
        let sided: [bool; 2] = std::array::from_fn(|axis| self.joins[axis].contains(&key[axis]));
        Ok(match self.jets.entry(key) {
            Entry::Occupied(entry) => entry.into_mut(),
            Entry::Vacant(entry) => {
                let count = sided.map(|both| 1 + usize::from(both));
                // The fixed cubic derivative table and four vector jets.
                dec.charge_work(1024 * (count[0] * count[1]) as u64)?;
                let [u, v] = entry.key().each_ref().map(Rational::to_f64_nearest);
                let mut values = [Vector3::new(0.0, 0.0, 0.0); 4];
                for &left_u in &[false, true][..count[0]] {
                    for &left_v in &[false, true][..count[1]] {
                        let jet = offset_jet(
                            &self.approx,
                            Vector2::new(u, v),
                            [left_u, left_v],
                            self.distance64,
                        )?;
                        for (sum, value) in values.iter_mut().zip(jet) {
                            *sum = *sum + value;
                        }
                    }
                }
                let values = values.map(|value| value / (count[0] * count[1]) as f64);
                let mut jet = [(); 4].map(|_| [(); 3].map(|_| Rational::zero()));
                for (point, value) in jet.iter_mut().zip(values) {
                    for (coordinate, value) in point.iter_mut().zip([value.x, value.y, value.z]) {
                        let exact = Rational::from_f64_exact(value)
                            .ok_or_else(|| failure("nonfinite offset jet"))?;
                        *coordinate = round_decimal(&exact, self.digits, dec)?;
                    }
                }
                entry.insert(jet)
            }
        })
    }

    fn controls(
        &mut self,
        bounds: &Bounds,
        dec: &mut Decider,
    ) -> Result<Vec<RationalPoint>, Refusal> {
        let [u, v] = bounds.each_ref().map(|[lo, hi]| hi - lo);
        let [mu, mv] = [-&u, -&v];
        let zero = Rational::zero();
        let mut points = reserve(16, dec)?;
        for (i, du) in [&zero, &u, &mu, &zero].into_iter().enumerate() {
            for (j, dv) in [&zero, &v, &mv, &zero].into_iter().enumerate() {
                let corner = [bounds[0][i / 2].clone(), bounds[1][j / 2].clone()];
                points.push(control(self.jet(corner, dec)?, du, dv, dec)?);
            }
        }
        Ok(points)
    }

    /// Samples only guide refinement. Acceptance uses the closed-rectangle proof.
    fn estimate(
        &self,
        bounds: &Bounds,
        net: &[RationalPoint],
        dec: &mut Decider,
    ) -> Result<f64, Refusal> {
        dec.charge_work(256 * 9)?;
        let uv = bounds
            .each_ref()
            .map(|axis| axis.each_ref().map(Rational::to_f64_nearest));
        let net: [[Vector3; 4]; 4] = std::array::from_fn(|i| {
            std::array::from_fn(|j| {
                let [x, y, z] = net[i * 4 + j].each_ref().map(Rational::to_f64_nearest);
                Vector3::new(x, y, z)
            })
        });
        let distance = self.distance64;
        let mut worst = 0.0_f64;
        for u in PROBES {
            for v in PROBES {
                let [x, y] = std::array::from_fn(|i| uv[i][0] + [u, v][i] * (uv[i][1] - uv[i][0]));
                let j = evaluate_simple(&self.approx, Vector2::new(x, y), 1, 1, [false; 2], true)
                    .map_err(|e| failure(format!("offset witness derivatives: {e:?}")))?;
                let n = j[2].cross(j[1]);
                let l = n.length();
                if l <= 0.0 || !l.is_finite() {
                    return Err(failure("adaptive offset witness normal is unresolved"));
                }
                let target = j[0] + n * (distance / l);
                worst = worst.max((cubic(net.map(|row| cubic(row, v)), u) - target).length());
            }
        }
        Ok(worst)
    }

    fn certify_or_refine(
        &mut self,
        spans: [&OffsetInterval; 2],
        dec: &mut Decider,
    ) -> Result<Option<usize>, Refusal> {
        let bounds = spans.map(|span| span.bounds.clone());
        if self.proved.contains_key(&bounds) {
            return Ok(None);
        }
        let points = self.controls(&bounds, dec)?;
        if self.estimate(&bounds, &points, dec)? <= 0.45 * self.target64 {
            let patch = RationalSplineSurface::bicubic_bezier(
                bounds.each_ref().map(|x| x.each_ref()),
                points,
                dec,
            )?
            .to_offset_fit(dec)?;
            if let Some(bound) = patch.normal_offset_span_within(
                self.source,
                spans.map(|span| span.source_span),
                [3; 2],
                self.distance,
                &self.target,
                dec,
            )? {
                self.proved.insert(bounds, bound);
                return Ok(None);
            }
        }
        let mut scores = [0.0_f64; 2];
        for (axis, span) in spans.into_iter().enumerate() {
            for child in split(span, dec)? {
                let mut region = bounds.clone();
                region[axis] = child.bounds;
                let points = self.controls(&region, dec)?;
                scores[axis] = scores[axis].max(self.estimate(&region, &points, dec)?);
            }
        }
        Ok(Some(usize::from(scores[1] < scores[0])))
    }

    fn finish(
        &mut self,
        axes: &[Vec<OffsetInterval>; 2],
        tolerance: &Rational,
        dec: &mut Decider,
    ) -> Result<CertifiedSplineOffset, Refusal> {
        let ends = axes.each_ref().map(|spans| {
            spans
                .iter()
                .map(|span| &span.bounds[0])
                .chain(std::iter::once(&spans.last().unwrap().bounds[1]))
                .collect::<Vec<_>>()
        });
        // Interior knots have multiplicity two. At node i the two controls
        // are P_i − h_left P'_i/3 and P_i + h_right P'_i/3. Inserting the
        // knot once gives the shared Bezier endpoint P_i. The tensor product
        // gives the proved patches, including their mixed jet terms.
        let knots = ends.each_ref().map(|ends| {
            ends.iter()
                .enumerate()
                .flat_map(|(i, &t)| {
                    std::iter::repeat_n(
                        t.clone(),
                        if i == 0 || i + 1 == ends.len() { 4 } else { 2 },
                    )
                })
                .collect()
        });
        let shifts = ends.each_ref().map(|ends| {
            (0..ends.len())
                .flat_map(|i| {
                    let lower = if i == 0 {
                        Rational::zero()
                    } else {
                        ends[i - 1] - ends[i]
                    };
                    let upper = if i + 1 == ends.len() {
                        Rational::zero()
                    } else {
                        ends[i + 1] - ends[i]
                    };
                    [(ends[i], lower), (ends[i], upper)]
                })
                .collect::<Vec<_>>()
        });
        let count = shifts.each_ref().map(Vec::len);
        let mut points = reserve(product(count[0], count[1])?, dec)?;
        for (u, du) in &shifts[0] {
            for (v, dv) in &shifts[1] {
                points.push(control(
                    self.jet([(*u).clone(), (*v).clone()], dec)?,
                    du,
                    dv,
                    dec,
                )?);
            }
        }
        let weights = vec![Rational::one(); points.len()];
        let unrounded = RationalSplineSurface::new([3; 2], knots, count, points, weights, dec)?;
        let mut max = Rational::zero();
        for (i, u) in axes[0].iter().enumerate() {
            for (j, v) in axes[1].iter().enumerate() {
                let bounds = [u.bounds.clone(), v.bounds.clone()];
                // Only four controls per axis are active on this span.
                // Extracting the full net again for every cell is quadratic.
                let start = [2 * i, 2 * j];
                let knots = unrounded.knots();
                let local_knots =
                    [0, 1].map(|axis| knots[axis][start[axis]..start[axis] + 8].to_vec());
                let local_points = (start[0]..start[0] + 4)
                    .flat_map(|row| {
                        let first = row * count[1] + start[1];
                        unrounded.controls()[first..first + 4].iter().cloned()
                    })
                    .collect();
                let local = RationalSplineSurface::new(
                    [3; 2],
                    local_knots,
                    [4; 2],
                    local_points,
                    vec![Rational::one(); 16],
                    dec,
                )?;
                let tile = local.extracted(bounds.each_ref().map(|axis| axis.each_ref()), dec)?;
                let certified = self.controls(&bounds, dec)?;
                if tile.control_count() != [4; 2]
                    || tile.weights().iter().any(|w| w != &Rational::one())
                {
                    return Err(failure(
                        "assembled offset cell is not a unit-weight bicubic",
                    ));
                }
                for (actual, proved) in tile.controls().iter().zip(certified) {
                    for (a, b) in actual.iter().zip(&proved) {
                        if !dec.exact_eq(a, b)? {
                            return Err(failure(
                                "assembled offset cell differs from the proved patch",
                            ));
                        }
                    }
                }
                let bound = &self.proved[&bounds];
                if dec.exact_cmp(bound, &max)?.is_gt() {
                    max = dec.exact_clone(bound)?;
                }
            }
        }
        let mut rounded_points = reserve(unrounded.controls().len(), dec)?;
        let mut rounding = Rational::zero();
        for point in unrounded.controls() {
            let mut rounded = [(); 3].map(|_| Rational::zero());
            let mut shift = Rational::zero();
            for (out, value) in rounded.iter_mut().zip(point) {
                *out = round_decimal(value, self.digits, dec)?;
                let difference = dec.exact_sub(out, value)?.abs();
                shift = dec.exact_add(&shift, &difference)?;
            }
            if dec.exact_cmp(&shift, &rounding)?.is_gt() {
                rounding = shift;
            }
            rounded_points.push(rounded);
        }
        // Unit weights make the pointwise change a convex combination of
        // the control changes. Rounding does not alter knot multiplicities.
        let error_upper_mm = dec.exact_add(&max, &rounding)?;
        if dec.exact_cmp(&error_upper_mm, tolerance)?.is_gt() {
            return Err(failure(
                "adaptive offset control rounding exceeds tolerance",
            ));
        }
        let net = RationalSplineSurface::new(
            [3; 2],
            unrounded.knots().map(<[Rational]>::to_vec),
            count,
            rounded_points,
            unrounded.weights().to_vec(),
            dec,
        )?;
        Ok(CertifiedSplineOffset {
            net,
            error_upper_mm,
        })
    }
}

fn needs_kink_strip(degree: usize, left: &OffsetInterval, right: &OffsetInterval) -> bool {
    right.source_span - left.source_span + 1 >= degree
}

pub(super) fn fit_kind(degrees: [usize; 2], initial: &[Vec<OffsetInterval>; 2]) -> (bool, bool) {
    let ruled = degrees.contains(&1) && initial.iter().any(|axis| axis.len() > 1);
    let kinked = initial.iter().zip(degrees).any(|(axis, degree)| {
        axis.windows(2)
            .any(|pair| needs_kink_strip(degree, &pair[0], &pair[1]))
    });
    (ruled, kinked)
}

pub(super) fn fit(
    source: &RationalSplineSurface,
    carrier: &BSplineSurface,
    initial: &[Vec<OffsetInterval>; 2],
    distance: &Rational,
    tolerance: &Rational,
    digits: u32,
    dec: &mut Decider,
) -> Result<Option<CertifiedSplineOffset>, Refusal> {
    let (ruled, kinked) = fit_kind(source.degrees(), initial);
    let approx = approximation(source, dec)?;
    let distance64 = distance.to_f64_nearest();
    let target = tolerance * &Rational::from_ratio(49, 50).unwrap();
    let target64 = target.to_f64_nearest();
    let (mut axes, joins) = if kinked {
        let kinks::Plan {
            axes,
            joins,
            precut,
        } = kinks::plan(&approx, initial, distance64, target64, dec)?;
        if !precut && !ruled {
            return Ok(None);
        }
        (axes, joins)
    } else {
        (initial.clone(), [BTreeSet::new(), BTreeSet::new()])
    };
    let mut fit = Fit {
        source: carrier,
        approx,
        distance,
        target,
        jets: BTreeMap::new(),
        proved: BTreeMap::new(),
        digits,
        joins,
        distance64,
        target64,
    };
    for _ in 0..14 {
        let [nu, nv] = axes.each_ref().map(|axis| axis.len());
        if product(nu, nv)? > 2048 {
            break;
        }
        dec.reserve_exact_steps((nu + nv) as u64)?;
        let mut refine = [vec![false; nu], vec![false; nv]];
        for (i, u) in axes[0].iter().enumerate() {
            for (j, v) in axes[1].iter().enumerate() {
                if refine[0][i] && refine[1][j] {
                    continue;
                }
                if let Some(axis) = fit.certify_or_refine([u, v], dec)? {
                    refine[axis][[i, j][axis]] = true;
                }
            }
        }
        if refine.iter().all(|axis| !axis.contains(&true)) {
            return fit.finish(&axes, tolerance, dec).map(Some);
        }
        for (axis, splits) in axes.iter_mut().zip(refine) {
            let mut next = reserve(
                axis.len() + splits.iter().filter(|split| **split).count(),
                dec,
            )?;
            for (span, refine) in axis.drain(..).zip(splits) {
                if refine {
                    next.extend(split(&span, dec)?);
                } else {
                    next.push(span);
                }
            }
            *axis = next;
        }
    }
    Err(failure("adaptive offset could not certify the whole face"))
}
