//! Cut two oppositely winding rims into one closed UV wire. The cut is
//! internal to the face: neither rim nor its shared anchor moves.
use super::*;
use crate::tolerant::{TolerantBody, TolerantFace, native::NativeSurface};

type Uv = [f64; 2];
type Point = [f64; 3];

pub(super) struct Band {
    // A sphere's vertex loop becomes a collapsed rim.
    rims: [Vec<(usize, bool)>; 2],
    vertices: [usize; 2],
    sides: [[Uv; 2]; 2],
    offsets: [f64; 2],
    pub(super) bounded_u: Option<[[f64; 2]; 2]>,
    controls: Vec<Point>,
}

fn align_rim(pair: &mut [Uv; 2], low: &mut f64, period: f64) -> f64 {
    let minimum = pair[0][0].min(pair[1][0]);
    let offset = ((*low - minimum) / period).round() * period;
    *low = minimum + offset;
    for point in pair {
        point[0] += offset;
    }
    offset
}

impl Band {
    pub(super) fn offset(&self, boundary: usize) -> f64 {
        self.offsets[boundary]
    }
}

// The two anchors can have different longitudes. A straight chord would
// then leave the surface. Interpolate the surface image of the UV segment
// by cubic spans and measure both sheets at independent stations.
fn fit_cut(
    surface: &NativeSurface,
    sides: [[Uv; 2]; 2],
    tolerance: f64,
    check: &mut SampledCheck,
    dec: &mut Decider,
) -> Result<Option<Vec<Point>>, Error> {
    let mut sample = |side: usize, t: f64| {
        let [a, b] = sides[side];
        let location = surface.location(interpolate(a, b, t))?;
        let point = surface.sample(location, dec)?;
        check.samples += 1;
        Ok::<_, Error>(point)
    };
    let first = sample(0, 0.)?.point_mm;
    let mut controls = Vec::new();
    for depth in 0..=8 {
        let spans = 1 << depth;
        controls.clear();
        controls.push(first);
        let mut maximum = 0_f64;
        for span in 0..spans {
            let parameter = |t: f64| (f64::from(span) + t) / f64::from(spans);
            let a = *controls.last().expect("span start");
            let b = sample(0, parameter(1. / 3.))?.point_mm;
            let c = sample(0, parameter(2. / 3.))?.point_mm;
            let d = sample(0, parameter(1.))?.point_mm;
            let p = interior(a, b, c, d);
            let q = interior(d, c, b, a);
            controls.extend([p, q, d]);
            for t in [0., 1. / 6., 0.5, 5. / 6., 1.] {
                let value = cubic([a, p, q, d], t);
                for side in 0..2 {
                    let actual = sample(side, parameter(t))?;
                    maximum =
                        maximum.max(distance(&actual.point_mm, &value) + actual.uncertainty_mm);
                }
            }
            if maximum > tolerance {
                if span == 0 && depth == 0 {
                    // Subdivision cannot bring distinct endpoints together.
                    for t in [0., 1.] {
                        let a = sample(0, t)?;
                        let b = sample(1, t)?;
                        if distance(&a.point_mm, &b.point_mm) + a.uncertainty_mm + b.uncertainty_mm
                            > tolerance
                        {
                            return Ok(None);
                        }
                    }
                }
                break;
            }
        }
        if maximum <= tolerance {
            check.maximum_residual_mm = maximum;
            check.converged = check.samples;
            return Ok(Some(controls));
        }
    }
    Ok(None)
}

impl Writer<'_> {
    pub(in super::super) fn plan_band(
        &mut self,
        builder: &Builder<'_>,
        body: &TolerantBody,
        face: &TolerantFace,
        trims: &BTreeMap<&str, Vec<&NativeTrim>>,
        dec: &mut Decider,
    ) -> Result<(), Error> {
        if face.loops.len() != 2 {
            return Ok(());
        }
        let Some(id) = builder.source_surface(&face.name, dec)? else {
            return Ok(());
        };
        let Some(surface) = self.import.native_surface(id) else {
            return Ok(());
        };
        use crate::geometry_source::Surface as Carrier;
        let geometry = builder.parsed.geometry(id, dec)?;
        let mut bounded_u = None;
        let (mut low, period) = match (&geometry, surface.periods()[0]) {
            (
                Geometry::Surface(
                    Carrier::Cylinder(..)
                    | Carrier::Cone(..)
                    | Carrier::Sphere(..)
                    | Carrier::Torus(..),
                ),
                Some(period),
            ) => (0., period),
            (Geometry::Surface(Carrier::Extrusion(..)), None) => {
                // A closed B-spline profile need not extend periodically.
                // Use the two actual chart limits; fit_cut checks that the
                // two generators agree before either rim is changed.
                let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
                for index in 0..surface.chart_count() {
                    let [Some(a), Some(b)] = &surface.domain(index)[0] else {
                        return Ok(());
                    };
                    lo = lo.min(a.to_f64_nearest());
                    hi = hi.max(b.to_f64_nearest());
                }
                if !lo.is_finite() || !hi.is_finite() || hi <= lo {
                    return Ok(());
                }
                bounded_u = Some([[lo, hi]; 2]);
                (lo, hi - lo)
            }
            _ => return Ok(()),
        };
        let mut rims = [Vec::new(), Vec::new()];
        let mut vertices = [0; 2];
        let mut ends = [[[0.; 2]; 2]; 2];
        let mut offsets = [0.; 2];
        let mut tolerance = 5e-8_f64;
        for (i, boundary) in face.loops.iter().enumerate() {
            if let Some(index) = boundary.vertex {
                if !matches!(geometry, Geometry::Surface(Carrier::Sphere(..))) {
                    return Ok(());
                }
                let vertex = &body.vertices[index];
                let position = vertex.source.point.each_ref().map(Rational::to_f64_nearest);
                let mut pole = None;
                for latitude in [-period / 4., period / 4.] {
                    let location = match surface.location([0., latitude]) {
                        Ok(location) => location,
                        Err(error) if crate::tolerant::native::control(&error) => {
                            return Err(error);
                        }
                        Err(_) => return Ok(()),
                    };
                    let sample = surface.sample(location, dec)?;
                    if distance(&position, &sample.point_mm) + sample.uncertainty_mm
                        <= vertex.tolerance_mm().to_f64_nearest().min(1e-7)
                    {
                        pole = Some(latitude);
                        break;
                    }
                }
                let Some(v) = pole else { return Ok(()) };
                vertices[i] = index;
                ends[i] = [[0., v], [period, v]];
                if (v > 0.) == face.same_sense {
                    ends[i].reverse();
                }
                continue;
            }
            if boundary.edges.len() != 1 {
                // A split parallel may wind once even though none of its
                // edges closes. Keep the admitted order and branch. A hole,
                // turnaround or second winding is not a rim.
                if boundary.edges.is_empty() || bounded_u.is_some() {
                    return Ok(());
                }
                let mut start: Option<Uv> = None;
                let mut end = [0.; 2];
                let mut sign = 0.;
                for (index, usage) in boundary.edges.iter().enumerate() {
                    let edge = &body.edges[usage.edge];
                    let Some(trim) = trims.get(edge.name.as_str()).and_then(|uses| {
                        uses.iter().find(|t| {
                            t.face == face.name && t.boundary == i && t.use_index == index
                        })
                    }) else {
                        return Ok(());
                    };
                    if trim.projected.is_some() || trim.source_pcurve.is_some() || edge.degenerate {
                        return Ok(());
                    }
                    for station in &trim.samples {
                        let uv = station.surface.parameters;
                        if let Some(first) = start {
                            let du: f64 = uv[0] - end[0];
                            if (uv[1] - first[1]).abs() > 1e-8 * uv[1].abs().max(1.)
                                || du * sign < -1e-9 * period
                            {
                                return Ok(());
                            }
                            if sign == 0. && du.abs() > 1e-9 * period {
                                sign = du.signum();
                            }
                        } else {
                            start = Some(uv);
                            vertices[i] = edge.vertices[usize::from(!usage.forward)];
                        }
                        end = uv;
                    }
                    tolerance = tolerance.min(edge.tolerance_mm().to_f64_nearest());
                    rims[i].push((usage.edge, usage.forward == boundary.orientation));
                }
                let mut pair = [start.expect("sampled rim"), end];
                if !boundary.orientation {
                    pair.reverse();
                    rims[i].reverse();
                }
                if ((pair[1][0] - pair[0][0]).abs() / period - 1.).abs() > 1e-8 {
                    return Ok(());
                }
                offsets[i] = align_rim(&mut pair, &mut low, period);
                ends[i] = pair;
                continue;
            }
            let usage = &boundary.edges[0];
            let edge = &body.edges[usage.edge];
            let Some(curve) = builder.source_curve(&edge.name, dec)? else {
                return Ok(());
            };
            if edge.vertices[0] != edge.vertices[1]
                || parameter_kind(builder, curve, dec)?
                    != Some(if bounded_u.is_some() { 2 } else { 1 })
            {
                return Ok(());
            }
            let Some(trim) = trims
                .get(edge.name.as_str())
                .and_then(|uses| uses.iter().find(|t| t.face == face.name && t.boundary == i))
            else {
                return Ok(());
            };
            if trim.projected.is_some()
                || trim.reparametrised.is_some()
                || trim.source_pcurve.is_some()
            {
                return Ok(());
            }
            let samples = &trim.samples;
            let mut pair = [
                samples[0].surface.parameters,
                self.whole_turn_end(edge, curve, id, trim, dec)?
                    .unwrap_or(samples.last().expect("rim").surface.parameters),
            ];
            if let Some(limits) = &mut bounded_u {
                if trim.reconstructed || samples.len() < 4 {
                    return Ok(());
                }
                let inner = &samples[1..samples.len() - 1];
                let width = inner.last().expect("interior").surface.parameters[0]
                    - inner[0].surface.parameters[0];
                if width.abs() < period * 0.5
                    || inner.windows(2).any(|s| {
                        (s[1].surface.parameters[0] - s[0].surface.parameters[0]) * width <= 0.
                    })
                {
                    return Ok(());
                }
                if width < 0. {
                    limits[i].reverse();
                }
                pair[0][0] = limits[i][0];
                pair[1][0] = limits[i][1];
            }
            if !boundary.orientation {
                pair.reverse();
            }
            let span = pair[1][0] - pair[0][0];
            if (span.abs() / period - 1.).abs() > 1e-8
                || samples.iter().any(|s| {
                    (s.surface.parameters[1] - pair[0][1]).abs() > 1e-8 * pair[0][1].abs().max(1.)
                })
            {
                return Ok(());
            }
            offsets[i] = align_rim(&mut pair, &mut low, period);
            ends[i] = pair;
            vertices[i] = edge.vertices[0];
            rims[i].push((usage.edge, usage.forward == boundary.orientation));
            tolerance = tolerance.min(edge.tolerance_mm().to_f64_nearest());
        }
        for i in 0..2 {
            if rims[i].is_empty() {
                for uv in &mut ends[i] {
                    uv[0] += low;
                }
            }
        }
        // The seam basis runs up the chart regardless of source bound order.
        if ends[0][0][1] > ends[1][0][1] {
            ends.swap(0, 1);
            rims.swap(0, 1);
            vertices.swap(0, 1);
        }
        let [[a, b], [c, d]] = ends;
        if vertices[0] == vertices[1]
            || (b[0] > a[0]) == (d[0] > c[0])
            || ((b[0] - a[0]) * (c[1] - b[1]) > 0.) != face.same_sense
        {
            return Ok(());
        }
        let sides = [[b, c], [a, d]];
        let mut check = SampledCheck {
            body: body.name.clone(),
            scope: face.name.clone(),
            check: "export.periodic-seam-sampled-correspondence",
            samples: 0,
            maximum_residual_mm: 0.,
            converged: 0,
        };
        let controls = match fit_cut(surface, sides, tolerance, &mut check, dec) {
            Ok(Some(controls)) => controls,
            Err(error) if crate::tolerant::native::control(&error) => return Err(error),
            _ => return Ok(()),
        };
        self.checks.push(check);
        self.bands.insert(
            face.name.clone(),
            Band {
                rims,
                vertices,
                sides,
                offsets,
                bounded_u,
                controls,
            },
        );
        Ok(())
    }

    pub(in super::super) fn band_bound(
        &mut self,
        builder: &mut Builder<'_>,
        face: &TolerantFace,
        surface: u64,
        vertices: &[Option<u64>],
        edges: &[Option<u64>],
    ) -> Result<Option<u64>, Error> {
        let Some(band) = self.bands.remove(&face.name) else {
            return Ok(None);
        };
        let scale = self.import.source.mm_per_unit.to_f64_nearest();
        let spans = (band.controls.len() - 1) / 3;
        let mut points = Vec::with_capacity(band.controls.len());
        for point in band.controls {
            let coords = point
                .into_iter()
                .map(|x| number(x / scale))
                .collect::<Result<_, _>>()?;
            points.push(builder.add("CARTESIAN_POINT", vec![text(""), Param::List(coords)])?);
        }
        let knots = (0..=spans)
            .map(|i| number(i as f64 / spans as f64))
            .collect::<Result<_, _>>()?;
        let mult = (0..=spans)
            .map(|i| Param::Number(if i == 0 || i == spans { "4" } else { "3" }.into()))
            .collect();
        let anchors = [points[0], *points.last().expect("cut endpoint")];
        let basis = builder.add(
            "B_SPLINE_CURVE_WITH_KNOTS",
            vec![
                text(""),
                Param::Number("3".into()),
                references(points),
                Param::Enum("UNSPECIFIED".into()),
                boolean(false),
                boolean(false),
                Param::List(mult),
                Param::List(knots),
                Param::Enum("UNSPECIFIED".into()),
            ],
        )?;
        let mut traces = Vec::with_capacity(2);
        for [a, b] in band.sides {
            traces.push(self.spline(builder, surface, [(a, 0.), (b, 1.)].into_iter())?);
        }
        let seam = builder.add(
            "SEAM_CURVE",
            vec![
                text(""),
                reference_to(basis),
                references(traces),
                Param::Enum("CURVE_3D".into()),
            ],
        )?;
        let [start, end] = band
            .vertices
            .map(|i| vertices[i].expect("active rim vertex"));
        let edge = builder.add(
            "EDGE_CURVE",
            vec![
                text(""),
                reference_to(start),
                reference_to(end),
                reference_to(seam),
                boolean(true),
            ],
        )?;
        let mut uses = Vec::new();
        let mut second = 0;
        for (i, rim) in band.rims.into_iter().enumerate() {
            if i == 1 {
                second = uses.len();
            }
            if rim.is_empty() {
                let point = [start, end][i];
                let basis = builder.collapsed_curve(text(""), anchors[i])?;
                let a = band.sides[1 - i][i];
                let b = band.sides[i][i];
                let trace = self.spline(builder, surface, [(a, 0.), (b, 1.)].into_iter())?;
                let curve = builder.add(
                    "SURFACE_CURVE",
                    vec![
                        text(""),
                        reference_to(basis),
                        references([trace]),
                        Param::Enum("CURVE_3D".into()),
                    ],
                )?;
                let pole = builder.add(
                    "EDGE_CURVE",
                    vec![
                        text(""),
                        reference_to(point),
                        reference_to(point),
                        reference_to(curve),
                        boolean(true),
                    ],
                )?;
                uses.push(builder.oriented(pole, true)?);
            } else {
                for (index, forward) in rim {
                    uses.push(builder.oriented(edges[index].expect("active rim"), forward)?);
                }
            }
            uses.push(builder.oriented(edge, i == 0)?);
        }
        if face.same_sense {
            uses.rotate_left(second);
        }
        let wire = builder.add("EDGE_LOOP", vec![text(""), references(uses)])?;
        Ok(Some(builder.add(
            "FACE_OUTER_BOUND",
            vec![text(""), reference_to(wire), boolean(true)],
        )?))
    }
}
