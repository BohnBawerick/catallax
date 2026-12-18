//! Rings on a closed spline band.
//!
//! A band is a spline face that is a whole closed band of its source: an
//! atlas face whose source closes along one axis and whose charts cover all
//! of it, as a loft through closed sections is. Its trims live in the
//! source's parameter box, so its seam is the source's closing row and each
//! ring on it needs a vertex where it crosses that row. A ring that is a
//! traced curve is fitted over the band's own parameter, which runs once
//! round the ring, so the fitted curve, its u/v curves and the band's seam
//! all meet at that vertex.

use super::*;
use catallax_shapes::SplineBoundary;

/// A spline face that is a whole closed band of its source.
pub(super) struct Band<'a> {
    pub(super) surface: &'a Surface64,
    pub(super) region: [[f64; 2]; 2],
    pub(super) axis: usize,
}

impl Band<'_> {
    fn width(&self) -> f64 {
        self.region[self.axis][1] - self.region[self.axis][0]
    }

    /// The band's parameters at `point`, from `seed`, within the sample
    /// tolerance of the point.
    fn parameters(
        &self,
        point: [f64; 3],
        seed: Option<[f64; 2]>,
        sample: f64,
        dec: &mut Decider,
    ) -> Result<[f64; 2], Refusal> {
        let uv = self.surface.invert(point, self.region, seed, dec)?;
        if distance(self.surface.point(uv), point) > sample {
            return Err(fit_failure("a ring point has no band parameter"));
        }
        Ok(uv)
    }
}

/// A band's binary64 carrier, its parameter region and the axis along which
/// it closes.
pub(super) type BandCarrier = (Surface64, [[f64; 2]; 2], usize);

/// The band beside a face, from its carrier, if it is one.
pub(super) fn band_carrier(
    surface: &Surface,
    dec: &mut Decider,
) -> Result<Option<BandCarrier>, Refusal> {
    let Surface::BSpline(SplineSupport::RationalAtlas(atlas)) = surface else {
        return Ok(None);
    };
    let mut bounds: Option<[[Rational; 2]; 2]> = None;
    for chart in atlas.charts() {
        let domain = chart.patch().domain();
        bounds = Some(match bounds {
            None => domain.clone(),
            Some(box_) => std::array::from_fn(|axis| {
                [
                    box_[axis][0].clone().min(domain[axis][0].clone()),
                    box_[axis][1].clone().max(domain[axis][1].clone()),
                ]
            }),
        });
    }
    let Some(bounds) = bounds else {
        return Ok(None);
    };
    let Some(axis) = closed_axis(atlas, &bounds) else {
        return Ok(None);
    };
    let region = bounds.map(|side| side.map(|value| value.to_f64_nearest()));
    Ok(Some((Surface64::new(atlas.source(), dec)?, region, axis)))
}

/// Where a ring crosses its band's seam: the trace piece, in the curve's own
/// order, the share along it there, and the point at 128 bits.
pub(super) struct RingStart {
    pub(super) piece: usize,
    pub(super) share: f64,
    pub(super) point: [Rational; 3],
}

fn evaluate(
    piece: &catallax_intersect::TracePiece,
    share: f64,
    dec: &mut Decider,
) -> Result<[f64; 3], Refusal> {
    dec.charge_work(1)?;
    let t = exact(share)?;
    let value = piece.evaluate(&Ball::from_rational(&t, SAMPLE_BITS), dec)?;
    Ok(value.map(|c| c.mid().to_f64_nearest()))
}

/// Sixteen samples a piece, in the curve's own order, find where the band
/// parameter along the closed axis passes the seam, and secant steps on
/// that piece's share close in on it. The ring must wind once round the
/// band and cross its seam once.
pub(super) fn ring_start(
    model: &Model,
    edge: EdgeId,
    band: &Band<'_>,
    sample: f64,
    dec: &mut Decider,
) -> Result<RingStart, Refusal> {
    let trace =
        catallax_intersect::trace(model.geom(), model.edge(edge).curve, None, None, dec)?.value;
    let pieces = trace.pieces();
    if pieces.is_empty() {
        return Err(fit_failure("a ring has no retained trace pieces"));
    }
    let axis = band.axis;
    let lo = band.region[axis][0];
    let width = band.width();
    // Each sample: piece, share, band parameters, the closed axis's value
    // followed continuously round the ring.
    let mut samples: Vec<(usize, f64, [f64; 2], f64)> = Vec::new();
    for (index, piece) in pieces.iter().enumerate() {
        for j in usize::from(index > 0)..=16 {
            let share = j as f64 / 16.0;
            let point = evaluate(piece, share, dec)?;
            let seed = samples.last().map(|sample| sample.2);
            let uv = band.parameters(point, seed, sample, dec)?;
            let unwrapped = match samples.last() {
                None => uv[axis],
                Some((_, _, previous, followed)) => {
                    let step = uv[axis] - previous[axis];
                    followed + step - (step / width).round() * width
                }
            };
            samples.push((index, share, uv, unwrapped));
        }
    }
    let turn = samples.last().expect("samples").3 - samples[0].3;
    if (turn.abs() - width).abs() > width * 1e-6 {
        return Err(fit_failure(format!(
            "a ring turns {turn:e} round a band of period {width:e}, not once"
        )));
    }
    let seam_gap = |followed: f64| {
        let turns = ((followed - lo) / width).round();
        followed - (lo + turns * width)
    };
    let close = width * 1e-14;
    let at = |piece: usize, share: f64, dec: &mut Decider| -> Result<RingStart, Refusal> {
        let t = exact(share)?;
        let value = pieces[piece].evaluate(&Ball::from_rational(&t, BITS), dec)?;
        Ok(RingStart {
            piece,
            share,
            point: value.map(|c| c.mid()),
        })
    };
    // A sample on the seam is the start.
    if let Some((piece, share, _, _)) = samples
        .iter()
        .find(|sample| seam_gap(sample.3).abs() <= close)
    {
        return at(*piece, *share, dec);
    }
    // Whole periods are small, so they compare as integers.
    let period = |followed: f64| ((followed - lo) / width).floor() as i64;
    let crossings: Vec<usize> = (0..samples.len() - 1)
        .filter(|&i| period(samples[i].3) != period(samples[i + 1].3))
        .collect();
    let [crossing] = crossings.as_slice() else {
        return Err(fit_failure(format!(
            "a ring crosses its band's seam {} times",
            crossings.len()
        )));
    };
    let (a, b) = (&samples[*crossing], &samples[crossing + 1]);
    let seam = lo + period(a.3).max(period(b.3)) as f64 * width;
    // Both ends on the later sample's piece: across a piece boundary the
    // earlier sample is that piece's start.
    let piece = b.0;
    let (mut sa, mut fa) = (if a.0 == piece { a.1 } else { 0.0 }, a.3 - seam);
    let (mut sb, mut fb) = (b.1, b.3 - seam);
    let mut ua = (a.2, a.3);
    for _ in 0..64 {
        let share = sa + (sb - sa) * (fa / (fa - fb)).clamp(1.0 / 64.0, 63.0 / 64.0);
        let point = evaluate(&pieces[piece], share, dec)?;
        let uv = band.parameters(point, Some(ua.0), sample, dec)?;
        let step = uv[axis] - ua.0[axis];
        let followed = ua.1 + step - (step / width).round() * width;
        let f = followed - seam;
        if f.abs() <= close || (sb - sa).abs() <= f64::EPSILON {
            return at(piece, share, dec);
        }
        if (f < 0.0) == (fa < 0.0) {
            (sa, fa, ua) = (share, f, (uv, followed));
        } else {
            (sb, fb) = (share, f);
        }
    }
    Err(fit_failure("a ring's seam crossing did not converge"))
}

/// The fitted closed curve of a traced ring and its u/v curves on each
/// parametric face beside it, in the edge's own direction from the vertex
/// at its band's seam round to the same vertex. The parameter is the band's
/// closed-axis parameter, scaled to [0, 1]: it runs once round the ring,
/// smoothly across the trace's pieces.
pub(super) fn fitted_ring(
    model: &Model,
    id: EdgeId,
    uses: &[FittedUse<'_>],
    planes: &[([f64; 3], [f64; 3])],
    vertex: &[Rational; 3],
    tolerances: &Tolerances,
    dec: &mut Decider,
) -> Result<(BSplineCurve, Vec<BSplineCurve>), Refusal> {
    let band_use = uses
        .iter()
        .position(|face_use| {
            matches!(face_use.face, ParametricFace::Spline(face) if face.periodic.is_some())
        })
        .ok_or_else(|| unsupported("a closed traced edge needs a closed band beside it"))?;
    let ParametricFace::Spline(band_face) = uses[band_use].face else {
        unreachable!("found above")
    };
    let axis = band_face.periodic.expect("found above");
    let band = Band {
        surface: &band_face.surface,
        region: band_face.region,
        axis,
    };
    let width = band.width();
    let start = ring_start(model, id, &band, tolerances.sample, dec)?;
    let vertex64 = vertex.each_ref().map(Rational::to_f64_nearest);
    if distance(
        start.point.each_ref().map(Rational::to_f64_nearest),
        vertex64,
    ) > tolerances.sample
    {
        return Err(fit_failure(
            "a ring's vertex is not where it crosses its band's seam",
        ));
    }
    let edge = model.edge(id);
    let forward = edge.sense == Sense::Same;
    let trace = catallax_intersect::trace(model.geom(), edge.curve, None, None, dec)?.value;
    let pieces = trace.pieces();
    let count = pieces.len();
    let mut best = f64::INFINITY;
    let mut tried = Vec::new();
    for density in DENSITIES {
        // The path round the ring in the edge's direction: (piece, share)
        // pairs from the seam crossing back to it. The band's parameter
        // speed may jump where pieces meet, at its source's span ends, so
        // each part of a piece is its own fitted segment and segments meet
        // with C0 continuity there.
        let mut path: Vec<(usize, f64)> = vec![(start.piece, start.share)];
        let mut breaks = vec![0];
        let first_part = if forward {
            1.0 - start.share
        } else {
            start.share
        };
        // A quintic segment interpolates six points at least.
        let steps = |part: f64| ((density as f64 * part).ceil() as usize).max(5);
        // A part of no length, where the seam crossing is a piece's end,
        // adds no point.
        let push_piece = |path: &mut Vec<(usize, f64)>,
                          breaks: &mut Vec<usize>,
                          piece: usize,
                          from: f64,
                          to: f64,
                          n: usize| {
            if from.total_cmp(&to).is_eq() {
                return;
            }
            // Cosine spacing gathers samples toward the segment's ends,
            // where an interpolant strays most.
            for j in 1..=n {
                let share = (1.0 - (std::f64::consts::PI * j as f64 / n as f64).cos()) / 2.0;
                path.push((piece, from + (to - from) * share));
            }
            breaks.push(path.len() - 1);
        };
        let (begin, end) = if forward { (1.0, 0.0) } else { (0.0, 1.0) };
        push_piece(
            &mut path,
            &mut breaks,
            start.piece,
            start.share,
            begin,
            steps(first_part),
        );
        for k in 1..count {
            let piece = if forward {
                (start.piece + k) % count
            } else {
                (start.piece + count - k) % count
            };
            push_piece(&mut path, &mut breaks, piece, end, begin, steps(1.0));
        }
        push_piece(
            &mut path,
            &mut breaks,
            start.piece,
            end,
            start.share,
            steps(1.0 - first_part),
        );
        if path.len() - 1 > MAX_SPANS {
            break;
        }
        let mut points = Vec::with_capacity(path.len());
        for (index, &(piece, share)) in path.iter().enumerate() {
            points.push(if index == 0 || index + 1 == path.len() {
                vertex64
            } else {
                evaluate(&pieces[piece], share, dec)?
            });
        }
        // Band parameters, followed continuously, give the fit's parameter.
        let mut band_uvs: Vec<[f64; 2]> = Vec::with_capacity(points.len());
        let mut followed = Vec::with_capacity(points.len());
        let mut sampled = true;
        for point in &points {
            let seed = band_uvs
                .last()
                .copied()
                .or(Some(uses[band_use].ends[0].approx));
            let uv = match band.parameters(*point, seed, tolerances.sample, dec) {
                Ok(uv) => uv,
                Err(_) => {
                    sampled = false;
                    break;
                }
            };
            let value = match (band_uvs.last(), followed.last()) {
                (Some(previous), Some(last)) => {
                    let step = uv[axis] - previous[axis];
                    last + step - (step / width).round() * width
                }
                _ => uv[axis],
            };
            band_uvs.push(uv);
            followed.push(value);
        }
        if !sampled {
            tried.push(format!("{density}: unsampled"));
            continue;
        }
        let rising = followed[followed.len() - 1] > followed[0];
        let [lo, hi] = band.region[axis];
        let base = if rising { lo } else { hi };
        let parameters: Vec<f64> = followed
            .iter()
            .map(|value| ((value - followed[0]) / width).abs())
            .collect();
        let last = parameters[parameters.len() - 1];
        if let Some(at) = parameters.windows(2).position(|pair| pair[1] <= pair[0]) {
            return Err(fit_failure(format!(
                "a ring's band parameter turns back at sample {at} of {}: {:e} then {:e} ({:?} then {:?}); it ends at {last:e} turns",
                parameters.len(),
                parameters[at],
                parameters[at + 1],
                path[at],
                path[at + 1],
            )));
        }
        if (last - 1.0).abs() > 1e-9 {
            return Err(fit_failure(format!(
                "a ring's band parameter ends at {last:e} turns, not one"
            )));
        }
        let mut parameters = parameters;
        *parameters.last_mut().expect("samples") = 1.0;
        // Every face's u/v rows: the band's closed axis runs from one side of
        // the seam to the other; other faces follow by continuity.
        let mut uv_rows = Vec::with_capacity(uses.len());
        for (index, face_use) in uses.iter().enumerate() {
            if index == band_use {
                uv_rows.push(
                    band_uvs
                        .iter()
                        .zip(&followed)
                        .map(|(uv, value)| {
                            let mut uv = *uv;
                            uv[axis] = base + (value - followed[0]);
                            uv
                        })
                        .collect::<Vec<_>>(),
                );
                continue;
            }
            let mut uvs = vec![face_use.ends[0].approx];
            for point in &points[1..points.len() - 1] {
                let uv = face_use
                    .face
                    .invert(*point, uvs.last().copied(), tolerances, dec)?;
                if distance(face_use.face.point(uv, dec)?, *point) > tolerances.sample {
                    sampled = false;
                    break;
                }
                uvs.push(uv);
            }
            uvs.push(face_use.ends[1].approx);
            uv_rows.push(uvs);
        }
        if !sampled {
            tried.push(format!("{density}: unsampled"));
            continue;
        }
        let (knots, controls) = piecewise_quintic(&parameters, &points, &breaks, dec)?;
        let mut uv_fits = Vec::with_capacity(uv_rows.len());
        for uvs in &uv_rows {
            uv_fits.push(piecewise_quintic(&parameters, uvs, &breaks, dec)?.1);
        }
        let mut worst = 0.0f64;
        let mut worst_at = (0, 0);
        for (index, pair) in parameters.windows(2).enumerate() {
            for share in CHECK_SHARES {
                dec.charge_work(1)?;
                let s = lerp([pair[0], pair[1]], share);
                let point = nurbs::evaluate(&knots, &controls, s);
                for (face, (face_use, uv_controls)) in uses.iter().zip(&uv_fits).enumerate() {
                    let uv = nurbs::evaluate(&knots, uv_controls, s);
                    let gap = distance(face_use.face.point(uv, dec)?, point);
                    if gap > worst {
                        worst = gap;
                        worst_at = (index, face);
                    }
                }
                for (origin, normal) in planes {
                    worst = worst.max(dot(sub(point, *origin), *normal).abs());
                }
            }
        }
        best = best.min(worst);
        tried.push(format!(
            "{density}: {worst:.2e} between samples {} and {} of {} ({:?}, {:?}) on face {} of {}, band face {band_use}",
            worst_at.0,
            worst_at.0 + 1,
            parameters.len(),
            path[worst_at.0],
            path[worst_at.0 + 1],
            worst_at.1,
            uses.len()
        ));
        if worst.is_nan() || worst > tolerances.fit {
            continue;
        }
        let domain = [&Rational::zero(), &Rational::one()];
        let curve = rational_curve(
            &knots,
            &controls,
            domain,
            [vertex.clone(), vertex.clone()],
            None,
            dec,
        )?;
        let mut uv_curves = Vec::with_capacity(uses.len());
        for (index, (face_use, uv_controls)) in uses.iter().zip(&uv_fits).enumerate() {
            let ends = if index == band_use {
                let side = |high: bool| {
                    let mut uv = face_use.ends[0].exact.clone();
                    uv[axis] = band_face.bounds[axis][usize::from(high)].clone();
                    [uv[0].clone(), uv[1].clone(), Rational::zero()]
                };
                [side(!rising), side(rising)]
            } else {
                face_use.ends.map(uv_end)
            };
            uv_curves.push(rational_curve(
                &knots,
                uv_controls,
                domain,
                ends,
                face_use.face.spline(),
                dec,
            )?);
        }
        return Ok((curve, uv_curves));
    }
    Err(fit_failure(format!(
        "a traced ring cannot fit within {:e} mm and the span allowance; best residual {best:e} mm, by samples per piece [{}]",
        tolerances.fit,
        tried.join(", ")
    )))
}

/// Quintic interpolants of each segment between breaks, joined with C0
/// continuity: a ring's band parameter runs smoothly within a piece, and the
/// sixth-order interpolant meets the fit tolerance with far fewer spans than
/// a cubic.
fn piecewise_quintic<const D: usize>(
    parameters: &[f64],
    values: &[[f64; D]],
    breaks: &[usize],
    dec: &mut Decider,
) -> Result<(Vec<f64>, Vec<[f64; D]>), Refusal> {
    let mut pieces = Vec::with_capacity(breaks.len() - 1);
    for pair in breaks.windows(2) {
        pieces.push(nurbs::interpolate_quintic(
            &parameters[pair[0]..=pair[1]],
            &values[pair[0]..=pair[1]],
            dec,
        )?);
    }
    Ok(nurbs::concatenate(pieces))
}

/// The two ends, in the trim's own direction, of a closed edge's use on a
/// band: the u/v curve's first and last points, which lie on the two sides
/// of the seam.
pub(super) fn ring_trim_ends(
    curve: &BSplineCurve,
    ascending: bool,
    sense: Sense,
) -> Option<[[Rational; 2]; 2]> {
    let controls: Vec<_> = curve.controls().collect();
    let point = |p: &Point3| Some([p.x.as_rational()?, p.y.as_rational()?]);
    let mut ends = [point(controls.first()?)?, point(controls.last()?)?];
    if !ascending {
        ends.reverse();
    }
    if sense == Sense::Reversed {
        ends.reverse();
    }
    Some(ends)
}

/// The seam of a band bounded by two rings: the source's closing row from
/// one ring's vertex to the other's, and the band's one loop round it.
/// The two uses of a band's seam: each one's edge, sense and u/v line.
pub(super) type SeamLines = [(usize, Sense, BSplineCurve); 2];

/// Returns the seam's u/v lines, by use sense, for the band's native trims.
pub(super) fn close_spline_band(
    face: &mut NumericalFace,
    edges: &mut Vec<NumericalEdge>,
    dec: &mut Decider,
) -> Result<Option<SeamLines>, Refusal> {
    let Surface::BSpline(SplineSupport::RationalAtlas(atlas)) = &face.surface else {
        return Ok(None);
    };
    let Some(axis) = [atlas.periodic_u(), atlas.periodic_v()]
        .iter()
        .position(|closed| *closed)
    else {
        return Ok(None);
    };
    let closed = |trim: &NumericalTrim| {
        let edge = &edges[trim.edge];
        edge.vertices[0] == edge.vertices[1]
    };
    let ([a], [b]) = (
        face.loops.first().map_or(&[][..], Vec::as_slice),
        face.loops.get(1).map_or(&[][..], Vec::as_slice),
    ) else {
        return Ok(None);
    };
    if face.loops.len() != 2 || !closed(a) || !closed(b) {
        return Ok(None);
    }
    let (mut a, mut b) = (a.clone(), b.clone());
    // The rings' uses leave the seam on opposite sides and wind opposite
    // ways: `a` ends where the seam's forward use starts.
    if a.uv[1][axis] != b.uv[0][axis] {
        std::mem::swap(&mut a, &mut b);
    }
    if a.uv[1][axis] != b.uv[0][axis]
        || b.uv[1][axis] != a.uv[0][axis]
        || a.uv[0][axis] == a.uv[1][axis]
    {
        return Err(fit_failure(
            "a closed band's rings do not wind opposite ways from its seam",
        ));
    }
    let other = 1 - axis;
    let boundary = [SplineBoundary::UMin, SplineBoundary::VMin][axis];
    let row = BSplineCurve::boundary(atlas.source(), boundary);
    let [from, to] = [edges[a.edge].vertices[0], edges[b.edge].vertices[0]];
    let (va, vb) = (a.uv[1][other].clone(), b.uv[0][other].clone());
    // The seam runs up its row's parameter.
    let ascending = va < vb;
    let seam = edges.len();
    edges.push(NumericalEdge {
        key: format!("{}:periodic-seam", face.key),
        curve: Curve::BSpline(row),
        vertices: if ascending { [from, to] } else { [to, from] },
        parameters: if ascending {
            [va.clone(), vb.clone()]
        } else {
            [vb.clone(), va.clone()]
        },
    });
    let use_of = |uv: [[Rational; 2]; 2]| {
        let sense = if uv[0][other] < uv[1][other] {
            Sense::Same
        } else {
            Sense::Reversed
        };
        NumericalTrim {
            tag: catallax_topology::numerical::CopyTag::Independent,
            edge: seam,
            sense,
            uv,
        }
    };
    let forward = use_of([a.uv[1].clone(), b.uv[0].clone()]);
    let backward = use_of([b.uv[1].clone(), a.uv[0].clone()]);
    if forward.sense == backward.sense {
        return Err(fit_failure("a closed band's seam uses run the same way"));
    }
    let line = |trim: &NumericalTrim, dec: &mut Decider| -> Result<BSplineCurve, Refusal> {
        let mut ends = trim.uv.clone();
        if trim.sense == Sense::Reversed {
            ends.reverse();
        }
        let parameters = &edges[seam].parameters;
        BSplineCurve::new(
            1,
            vec![
                parameters[0].clone(),
                parameters[0].clone(),
                parameters[1].clone(),
                parameters[1].clone(),
            ],
            ends.map(|[u, v]| Point3::new(u.into(), v.into(), Real::zero()))
                .to_vec(),
            vec![Real::one(); 2],
            dec,
        )
    };
    let lines = [
        (seam, forward.sense, line(&forward, dec)?),
        (seam, backward.sense, line(&backward, dec)?),
    ];
    face.loops = vec![vec![a, forward, b, backward]];
    Ok(Some(lines))
}
