//! Writes a boundary representation held in binary64 as STEP text, for the
//! importer's own admission to check. It claims nothing about the geometry.

use std::fmt::Write as _;

use catallax_numbers::{Decider, Rational, Refusal, current_operation_work};
use catallax_recipe::StepId;

use crate::ImportRefusal;
use crate::tolerant::{
    Error, ToleranceOptions,
    opened::{OpenedStep, Tier, open_step},
};

pub(crate) type Point = [f64; 3];

/// `x` without binary noise beyond the tenth decimal of a six-decimal number.
pub(crate) fn tidy(x: f64) -> f64 {
    let r = (x * 1e6).round() / 1e6;
    if (r - x).abs() < 1e-10 { r + 0.0 } else { x }
}

/// The exact value of a number as [`StepText`] writes it.
fn written(x: f64) -> Rational {
    Rational::parse(StepText::number(x).trim_end_matches('.')).expect("a finite decimal")
}

/// The listed entities as STEP references: `(#1,#2)`.
pub(crate) fn list(ids: &[u32]) -> String {
    let ids: Vec<String> = ids.iter().map(|id| format!("#{id}")).collect();
    format!("({})", ids.join(","))
}

/// Appends numbered entities to one file.
pub(crate) struct StepText {
    text: String,
    next: u32,
}

impl StepText {
    /// Opens a file. `source` says in plain words what it was made from.
    pub fn new(source: &str) -> Self {
        Self {
            text: format!(
                "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION(('{source}'),'2;1');\n\
                 FILE_NAME('solid.step','',(''),(''),'','','');\n\
                 FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\nENDSEC;\nDATA;\n"
            ),
            next: 1,
        }
    }

    pub fn add(&mut self, body: &str) -> u32 {
        let id = self.next;
        self.next += 1;
        writeln!(self.text, "#{id}={body};").expect("writing to a string");
        id
    }

    pub fn numbers(v: &[f64]) -> String {
        let parts: Vec<String> = v.iter().map(|&x| Self::number(x)).collect();
        format!("({})", parts.join(","))
    }

    pub fn number(x: f64) -> String {
        let s = format!("{}", tidy(x));
        if s.contains('.') { s } else { format!("{s}.") }
    }

    pub fn point(&mut self, p: Point) -> u32 {
        self.add(&format!("CARTESIAN_POINT('',{})", Self::numbers(&p)))
    }

    pub fn direction(&mut self, d: Point) -> u32 {
        self.add(&format!("DIRECTION('',{})", Self::numbers(&d)))
    }

    pub fn vertex(&mut self, p: Point) -> u32 {
        let p = self.point(p);
        self.add(&format!("VERTEX_POINT('',#{p})"))
    }

    pub fn placement(&mut self, origin: Point, axis: Point, x: Point) -> u32 {
        let (o, a, x) = (self.point(origin), self.direction(axis), self.direction(x));
        self.add(&format!("AXIS2_PLACEMENT_3D('',#{o},#{a},#{x})"))
    }

    /// A plane. A slanted one goes exactly through three of its written
    /// corners when it then holds the others as closely as the given plane.
    pub fn plane(&mut self, origin: Point, normal: Point, x: Point, corners: &[Point]) -> u32 {
        let p = match exact_plane(origin, normal, corners) {
            Some((origin, normal)) => {
                let o = self.point(origin);
                let a = self.add(&format!("DIRECTION('',{normal})"));
                self.add(&format!("AXIS2_PLACEMENT_3D('',#{o},#{a},$)"))
            }
            None => self.placement(origin, normal, x),
        };
        self.add(&format!("PLANE('',#{p})"))
    }

    pub fn line(&mut self, origin: Point, dir: Point) -> u32 {
        let (o, d) = (self.point(origin), self.direction(dir));
        let v = self.add(&format!("VECTOR('',#{d},1.)"));
        self.add(&format!("LINE('',#{o},#{v})"))
    }

    pub fn circle(&mut self, center: Point, axis: Point, x: Point, radius: f64) -> u32 {
        let p = self.placement(center, axis, x);
        self.add(&format!("CIRCLE('',#{p},{})", Self::number(radius)))
    }

    pub fn ellipse(&mut self, center: Point, axis: Point, x: Point, major: f64, minor: f64) -> u32 {
        let p = self.placement(center, axis, x);
        self.add(&format!(
            "ELLIPSE('',#{p},{},{})",
            Self::number(major),
            Self::number(minor)
        ))
    }

    /// Distinct knots and their multiplicities from a full knot vector.
    fn knots(all: &[f64]) -> (String, String) {
        let mut knots: Vec<f64> = Vec::new();
        let mut counts: Vec<u32> = Vec::new();
        for &k in all {
            if knots.last().is_some_and(|last| last.total_cmp(&k).is_eq()) {
                *counts.last_mut().expect("a knot") += 1;
            } else {
                knots.push(k);
                counts.push(1);
            }
        }
        let counts: Vec<String> = counts.iter().map(u32::to_string).collect();
        // Knots keep every digit: two that differ must not be written alike.
        let knots: Vec<String> = knots
            .iter()
            .map(|k| {
                let s = format!("{k}");
                if s.contains('.') { s } else { format!("{s}.") }
            })
            .collect();
        (
            format!("({})", counts.join(",")),
            format!("({})", knots.join(",")),
        )
    }

    /// A spline curve with its full knot vector; `weights` when it is rational.
    pub fn spline(&mut self, poles: &[Point], knots: &[f64], weights: Option<&[f64]>) -> u32 {
        let degree = knots.len() - poles.len() - 1;
        let poles: Vec<u32> = poles.iter().map(|&p| self.point(p)).collect();
        let (counts, knots) = Self::knots(knots);
        let poles = list(&poles);
        match weights {
            None => self.add(&format!(
                "B_SPLINE_CURVE_WITH_KNOTS('',{degree},{poles},.UNSPECIFIED.,.F.,.F.,\
                 {counts},{knots},.UNSPECIFIED.)"
            )),
            Some(w) => self.add(&format!(
                "(BOUNDED_CURVE() B_SPLINE_CURVE({degree},{poles},.UNSPECIFIED.,.F.,.F.) \
                 B_SPLINE_CURVE_WITH_KNOTS({counts},{knots},.UNSPECIFIED.) CURVE() \
                 GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_CURVE({}) \
                 REPRESENTATION_ITEM(''))",
                Self::numbers(w)
            )),
        }
    }

    /// A spline surface: rows of poles along u, each running along v.
    pub fn spline_surface(
        &mut self,
        rows: &[&[Point]],
        knots: [&[f64]; 2],
        weights: Option<Vec<&[f64]>>,
    ) -> u32 {
        let degrees = format!(
            "{},{}",
            knots[0].len() - rows.len() - 1,
            knots[1].len() - rows[0].len() - 1
        );
        let net: Vec<String> = rows
            .iter()
            .map(|row| {
                let ids: Vec<u32> = row.iter().map(|&p| self.point(p)).collect();
                list(&ids)
            })
            .collect();
        let net = net.join(",");
        let [(cu, ku), (cv, kv)] = knots.map(Self::knots);
        let flags = ".UNSPECIFIED.,.F.,.F.,.F.";
        match weights {
            None => self.add(&format!(
                "B_SPLINE_SURFACE_WITH_KNOTS('',{degrees},({net}),{flags},\
                 {cu},{cv},{ku},{kv},.UNSPECIFIED.)"
            )),
            Some(w) => {
                let w: Vec<String> = w.into_iter().map(Self::numbers).collect();
                self.add(&format!(
                    "(BOUNDED_SURFACE() B_SPLINE_SURFACE({degrees},({net}),{flags}) \
                     B_SPLINE_SURFACE_WITH_KNOTS({cu},{cv},{ku},{kv},.UNSPECIFIED.) \
                     GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_SURFACE(({})) \
                     REPRESENTATION_ITEM('') SURFACE())",
                    w.join(",")
                ))
            }
        }
    }

    /// A bound that is one point: a whole sphere or torus, or a cone's tip.
    pub fn point_bound(&mut self, vertex: u32) -> u32 {
        let lp = self.add(&format!("VERTEX_LOOP('',#{vertex})"));
        self.add(&format!("FACE_BOUND('',#{lp},.T.)"))
    }

    /// A bound of edges, each with whether it is walked along its curve.
    pub fn bound(&mut self, uses: &[(u32, bool)]) -> u32 {
        let uses: Vec<u32> = uses
            .iter()
            .map(|&(edge, forward)| {
                let sense = if forward { "T" } else { "F" };
                self.add(&format!("ORIENTED_EDGE('',*,*,#{edge},.{sense}.)"))
            })
            .collect();
        let lp = self.add(&format!("EDGE_LOOP('',{})", list(&uses)));
        self.add(&format!("FACE_BOUND('',#{lp},.T.)"))
    }

    /// An edge between two vertices, run along its curve or against it.
    pub fn edge(&mut self, ends: [u32; 2], curve: u32, along: bool) -> u32 {
        let sense = if along { "T" } else { "F" };
        self.add(&format!(
            "EDGE_CURVE('',#{},#{},#{curve},.{sense}.)",
            ends[0], ends[1]
        ))
    }

    pub fn face(&mut self, name: &str, bounds: &[u32], surface: u32, same: bool) -> u32 {
        let same = if same { "T" } else { "F" };
        self.add(&format!(
            "ADVANCED_FACE('{name}',{},#{surface},.{same}.)",
            list(bounds)
        ))
    }

    /// A surface model from its shells, each with whether it is closed and its faces.
    pub fn surface_model(&mut self, name: &str, shells: &[(bool, Vec<u32>)]) -> u32 {
        let shells: Vec<u32> = shells
            .iter()
            .map(|(closed, faces)| {
                let kind = if *closed {
                    "CLOSED_SHELL"
                } else {
                    "OPEN_SHELL"
                };
                self.add(&format!("{kind}('',{})", list(faces)))
            })
            .collect();
        self.add(&format!(
            "SHELL_BASED_SURFACE_MODEL('{name}',{})",
            list(&shells)
        ))
    }

    /// A solid from its outer shell's faces and each cavity's.
    pub fn solid(&mut self, name: &str, outer: &[u32], cavities: &[Vec<u32>]) -> u32 {
        let outer = self.add(&format!("CLOSED_SHELL('',{})", list(outer)));
        if cavities.is_empty() {
            return self.add(&format!("MANIFOLD_SOLID_BREP('{name}',#{outer})"));
        }
        let voids: Vec<u32> = cavities
            .iter()
            .map(|faces| {
                let shell = self.add(&format!("CLOSED_SHELL('',{})", list(faces)));
                self.add(&format!("ORIENTED_CLOSED_SHELL('',*,#{shell},.T.)"))
            })
            .collect();
        self.add(&format!(
            "BREP_WITH_VOIDS('{name}',#{outer},{})",
            list(&voids)
        ))
    }

    /// Closes the file with its solids, in millimetres and radians.
    pub fn finish(self, solids: &[u32]) -> Vec<u8> {
        self.finish_with_accuracy(solids, None)
    }

    /// Closes the file with its bodies, in millimetres and radians, stating
    /// the accuracy they are held to when the file states one.
    pub fn finish_with_accuracy(
        mut self,
        bodies: &[u32],
        accuracy_mm: Option<&Rational>,
    ) -> Vec<u8> {
        let mm = self.add("(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.))");
        let rad = self.add("(NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.))");
        let sr = self.add("(NAMED_UNIT(*) SI_UNIT($,.STERADIAN.) SOLID_ANGLE_UNIT())");
        let uncertainty = accuracy_mm.map(|value| {
            let mut text = value
                .to_decimal_exact()
                .unwrap_or_else(|| format!("{}", value.to_f64_nearest()));
            if !text.contains('.') && !text.contains('e') && !text.contains('E') {
                text.push('.');
            }
            self.add(&format!(
                "UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE({text}),#{mm},'','')"
            ))
        });
        let context = self.add(&format!(
            "(GEOMETRIC_REPRESENTATION_CONTEXT(3) {}GLOBAL_UNIT_ASSIGNED_CONTEXT((#{mm},#{rad},#{sr})) \
             REPRESENTATION_CONTEXT('',''))",
            uncertainty.map_or_else(String::new, |id| format!("GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#{id})) "))
        ));
        let shape = self.add(&format!(
            "ADVANCED_BREP_SHAPE_REPRESENTATION('',{},#{context})",
            list(bodies)
        ));
        let app = self.add("APPLICATION_CONTEXT('automotive design')");
        let mechanical = self.add(&format!("PRODUCT_CONTEXT('',#{app},'mechanical')"));
        let product = self.add(&format!("PRODUCT('part','part','',(#{mechanical}))"));
        let formation = self.add(&format!("PRODUCT_DEFINITION_FORMATION('','',#{product})"));
        let part = self.add(&format!(
            "PRODUCT_DEFINITION_CONTEXT('part definition',#{app},'design')"
        ));
        let design = self.add(&format!(
            "PRODUCT_DEFINITION('design','',#{formation},#{part})"
        ));
        let defined = self.add(&format!("PRODUCT_DEFINITION_SHAPE('','',#{design})"));
        self.add(&format!(
            "SHAPE_DEFINITION_REPRESENTATION(#{defined},#{shape})"
        ));
        self.text.push_str("ENDSEC;\nEND-ISO-10303-21;\n");
        self.text.into_bytes()
    }
}

/// A written solid that passed admission.
pub(crate) struct Admitted {
    pub sha256: String,
    pub opened: OpenedStep,
    /// Whether it is one exact solid, which an `import_step` step takes. The
    /// step may take others too; it has to be asked.
    pub takes_features: bool,
}

fn out_of_work() -> Refusal {
    Refusal::new(
        "numbers.operation-budget",
        "the work allowance ended before the solid was checked",
    )
}

/// Why the importer refused, in words for a user. Its own message names
/// checks and entities of a file nobody has seen.
fn plain(error: &Error) -> String {
    match error {
        Error::Source(ImportRefusal::SelfIntersecting { .. }) => {
            "some of its faces pass through each other"
        }
        Error::Source(ImportRefusal::NotSolid { .. }) => "its faces do not close into a solid",
        Error::Numerical(r) if r.code == "import.tolerant-non-manifold" => {
            "its faces do not close into a solid"
        }
        _ => "its faces, edges and corners do not fit together",
    }
    .into()
}

/// Opens written bytes and demands that every body is a checked solid. The
/// inner error says in words why one is not. The outer one is for a deadline
/// or a work allowance that ended first.
pub(crate) fn admit(step: &[u8], dec: &mut Decider) -> Result<Result<Admitted, String>, Refusal> {
    let sha256 = crate::sha256_hex(step);
    let id = StepId::new("solid").expect("a valid step name");
    let opened = crate::with_deadline(dec.deadline(), || {
        open_step(step, &sha256, &id, ToleranceOptions::default(), dec)
    });
    dec.check_deadline()?;
    let exhausted = current_operation_work().exhausted;
    let opened = match opened {
        Ok(opened) => opened,
        Err(_) if exhausted => return Err(out_of_work()),
        Err(e) => return Ok(Err(plain(&e))),
    };
    let open = opened
        .bodies()
        .iter()
        .find(|b| b.tier() == Tier::SurfaceBody);
    if let Some(body) = open {
        if exhausted {
            return Err(out_of_work());
        }
        let why = body.refusal().or(body.checked_refusal());
        return Ok(Err(
            why.map_or("its faces do not close into a solid".into(), plain)
        ));
    }
    // The tolerant reader closes any gap by widening an edge's tolerance and
    // recording it. Past the import cap that is an open solid, not a checked one.
    for i in 0..opened.bodies().len() {
        let Some(gap) = opened.known_mm(i) else {
            continue;
        };
        if *gap > ToleranceOptions::default().maximum_mm {
            return Ok(Err(format!(
                "its faces and edges miss each other by up to {} mm",
                gap.to_f64_nearest()
            )));
        }
    }
    let takes_features = opened.bodies().len() == 1
        && !opened.bodies()[0].approximate()
        && opened.exact(0).is_some();
    Ok(Ok(Admitted {
        sha256,
        opened,
        takes_features,
    }))
}

fn exact_plane(origin: Point, normal: Point, corners: &[Point]) -> Option<(Point, String)> {
    let sub = |a: Point, b: Point| -> Point { std::array::from_fn(|i| a[i] - b[i]) };
    let dot = |a: Point, b: Point| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    let norm = |a: Point| dot(a, a).sqrt();
    if normal.iter().filter(|x| **x == 0.0).count() == 2 {
        return None;
    }
    let corners: Vec<Point> = corners.iter().map(|p| p.map(tidy)).collect();
    let first = *corners.first()?;
    let farthest = |height: &dyn Fn(Point) -> f64| {
        corners
            .iter()
            .copied()
            .max_by(|a, b| height(*a).total_cmp(&height(*b)))
    };
    let second = farthest(&|p| norm(sub(p, first)))?;
    let span = norm(sub(second, first));
    if span <= 0.0 {
        return None;
    }
    let along = sub(second, first).map(|x| x / span);
    let height = |p: Point| {
        let d = sub(p, first);
        let t = dot(d, along);
        norm(sub(d, along.map(|x| x * t)))
    };
    let third = farthest(&height)?;
    if height(third) <= 1e-6 * span {
        return None;
    }
    let [o, p, q] = [first, second, third].map(|p| p.map(written));
    let less = |a: &[Rational; 3]| -> [Rational; 3] { std::array::from_fn(|i| &a[i] - &o[i]) };
    let (u, v) = (less(&p), less(&q));
    let n: [Rational; 3] = std::array::from_fn(|i| {
        let (j, k) = ((i + 1) % 3, (i + 2) % 3);
        &(&u[j] * &v[k]) - &(&u[k] * &v[j])
    });
    let approx = n.each_ref().map(Rational::to_f64_nearest);
    let size = norm(approx);
    if !(size.is_finite() && size > 0.0) {
        return None;
    }
    let through = approx.map(|x| x / size);
    let agree = dot(through, normal) / norm(normal);
    let off = |n: Point, o: Point| {
        corners
            .iter()
            .map(|&c| dot(sub(c, o), n).abs())
            .fold(0.0, f64::max)
    };
    if agree.abs() < 1.0 - 1e-9 || off(through, first) > off(normal, origin).max(1e-12) * 4.0 {
        return None;
    }
    let n = if agree < 0.0 { n.map(|x| -x) } else { n };
    let largest = n.iter().map(Rational::abs).max()?;
    let scaled: Option<Vec<String>> = n
        .iter()
        .map(|x| x.checked_div(&largest)?.to_decimal_exact())
        .collect();
    let parts = match scaled {
        Some(parts) => parts,
        None => n
            .iter()
            .map(Rational::to_decimal_exact)
            .collect::<Option<_>>()?,
    };
    let parts: Vec<String> = parts
        .into_iter()
        .map(|s| if s.contains('.') { s } else { format!("{s}.") })
        .collect();
    Some((first, format!("({})", parts.join(","))))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn written_numbers_drop_binary_noise_only() {
        assert_eq!(StepText::numbers(&[3.0, 0.1 + 0.2, -0.0]), "(3.,0.3,0.)");
        assert_eq!(StepText::number(2.0f64.sqrt()), "1.4142135623730951");
    }

    #[test]
    fn an_unclosed_topology_refusal_says_its_faces_do_not_close() {
        let error = Error::Numerical(Refusal::new(
            "import.tolerant-non-manifold",
            "body 0 shell open or nonmanifold",
        ));
        assert_eq!(plain(&error), "its faces do not close into a solid");
        let other = Error::Numerical(Refusal::new("import.tolerant-broken-topology", "other"));
        assert_eq!(
            plain(&other),
            "its faces, edges and corners do not fit together"
        );
    }

    #[test]
    fn a_slanted_plane_goes_exactly_through_its_corners() {
        let k = 0.5f64.sqrt();
        let corners = [
            [2.0, 0.0, 0.0],
            [0.0, 2.0, 0.0],
            [0.0, 2.0, 5.0],
            [2.0, 0.0, 5.0],
        ];
        let (origin, normal) = exact_plane([1.0, 1.0, 0.0], [k, k, 0.0], &corners).unwrap();
        assert_eq!((origin, normal.as_str()), ([2.0, 0.0, 0.0], "(1.,1.,0.)"));
    }
}
