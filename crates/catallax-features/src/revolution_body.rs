//! Numerical definitions of solids of revolution from a chain of revolved
//! spline spans.
//!
//! Each span is a full turn of a polynomial B-spline meridian about one
//! common axis. Its face is the whole carrier rectangle: a seam along the
//! meridian at v = 0, used at v = 0 and at v = 1, and a ring at each end of
//! the meridian. A ring is the carrier's own end row, so neighbouring spans
//! share it in the same parameter and every trim is a parameter line. Where
//! the meridian ends on the axis there is no ring: the face's loop closes
//! along the carrier row that is one point, the pole.

use catallax_numbers::{Decider, Rational, Real, Refusal};
use catallax_shapes::{
    BSplineCurve, Curve, Point3, SplineRevolution, SplineSupport, Surface, Vector3, turn,
    turn_knots,
};
use catallax_topology::Sense;
use catallax_topology::numerical::{
    CopyTag, NumericalDefinition, NumericalEdge, NumericalFace, NumericalTrim, NumericalVertex,
};

fn bad(detail: impl Into<String>) -> Refusal {
    Refusal::new("features.revolution-body", detail)
}

/// One revolved span of a meridian chain and the key of its face.
pub(crate) struct Piece {
    pub surface: SplineRevolution,
    pub key: String,
}

fn rational(point: &Point3) -> Result<[Rational; 3], Refusal> {
    point
        .rational_components()
        .map(|c| c.map(Clone::clone))
        .ok_or_else(|| bad("a revolution frame needs rational coordinates"))
}

fn rational_vector(vector: &Vector3) -> Result<[Rational; 3], Refusal> {
    rational(&Point3::new(
        vector.x.clone(),
        vector.y.clone(),
        vector.z.clone(),
    ))
}

fn point(coordinates: &[Rational; 3]) -> Point3 {
    Point3::new(
        Real::from(coordinates[0].clone()),
        Real::from(coordinates[1].clone()),
        Real::from(coordinates[2].clone()),
    )
}

struct Frame {
    origin: [Rational; 3],
    axis: [Rational; 3],
    radial: [Rational; 3],
    tangential: [Rational; 3],
}

impl Frame {
    fn at(&self, radius: &Rational, height: &Rational) -> [Rational; 3] {
        std::array::from_fn(|i| {
            &(&self.origin[i] + &(&self.axis[i] * height)) + &(&self.radial[i] * radius)
        })
    }
}

/// The ring at a meridian point: the carriers' end row there, the full
/// circle in v from 0 to 1.
fn ring(
    frame: &Frame,
    radius: &Rational,
    height: &Rational,
    dec: &mut Decider,
) -> Result<Curve, Refusal> {
    let centre = frame.at(&Rational::zero(), height);
    let (controls, weights) = turn()
        .iter()
        .map(|([along, across], weight)| {
            let a = radius * along;
            let b = radius * across;
            (
                point(&std::array::from_fn(|i| {
                    &(&centre[i] + &(&frame.radial[i] * &a)) + &(&frame.tangential[i] * &b)
                })),
                Real::from(weight.clone()),
            )
        })
        .unzip();
    Ok(Curve::BSpline(BSplineCurve::new(
        2,
        turn_knots(),
        controls,
        weights,
        dec,
    )?))
}

type P2 = [Rational; 2];

/// Halvings of two spans before their separation counts as unproved.
const SEPARATION_DEPTH: u32 = 24;

fn mix(a: &P2, b: &P2, s: &Rational) -> P2 {
    let r = &Rational::one() - s;
    [&(&a[0] * &r) + &(&b[0] * s), &(&a[1] * &r) + &(&b[1] * s)]
}

/// The Bezier spans of a clamped polynomial B-spline: every interior knot
/// inserted until it is as repeated as the degree.
fn bezier_spans(degree: usize, knots: &[Rational], controls: &[P2]) -> Vec<Vec<P2>> {
    let mut knots = knots.to_vec();
    let mut controls = controls.to_vec();
    let mut k = degree + 1;
    while k < controls.len() {
        let u = knots[k].clone();
        let mut multiplicity = knots[k..].iter().take_while(|x| **x == u).count();
        while multiplicity < degree {
            // Boehm's insertion of u into the span [knots[k - 1], knots[k]).
            let span = k - 1;
            let mut inserted = Vec::with_capacity(controls.len() + 1);
            for i in 0..=controls.len() {
                if i + degree <= span {
                    inserted.push(controls[i].clone());
                } else if i > span {
                    inserted.push(controls[i - 1].clone());
                } else {
                    let a = &(&u - &knots[i]) / &(&knots[i + degree] - &knots[i]);
                    inserted.push(mix(&controls[i - 1], &controls[i], &a));
                }
            }
            controls = inserted;
            knots.insert(k, u.clone());
            multiplicity += 1;
        }
        k += multiplicity;
    }
    (0..(controls.len() - 1) / degree)
        .map(|s| controls[s * degree..=s * degree + degree].to_vec())
        .collect()
}

fn halves(span: &[P2]) -> [Vec<P2>; 2] {
    let half = Rational::from_ratio(1, 2).expect("nonzero");
    let mut row = span.to_vec();
    let mut left = vec![row[0].clone()];
    let mut right = vec![row[row.len() - 1].clone()];
    while row.len() > 1 {
        row = row.windows(2).map(|w| mix(&w[0], &w[1], &half)).collect();
        left.push(row[0].clone());
        right.push(row[row.len() - 1].clone());
    }
    right.reverse();
    [left, right]
}

fn bounds(span: &[P2]) -> [[Rational; 2]; 2] {
    let mut lo = span[0].clone();
    let mut hi = span[0].clone();
    for p in &span[1..] {
        for axis in 0..2 {
            if p[axis] < lo[axis] {
                lo[axis] = p[axis].clone();
            }
            if p[axis] > hi[axis] {
                hi[axis] = p[axis].clone();
            }
        }
    }
    [lo, hi]
}

/// Proves two spans disjoint by halving until their control boxes part.
fn apart(a: &[P2], b: &[P2], depth: u32, dec: &mut Decider) -> Result<bool, Refusal> {
    dec.charge_work(1)?;
    let ([alo, ahi], [blo, bhi]) = (bounds(a), bounds(b));
    if (0..2).any(|axis| ahi[axis] < blo[axis] || bhi[axis] < alo[axis]) {
        return Ok(true);
    }
    if depth == 0 {
        return Ok(false);
    }
    let [a0, a1] = halves(a);
    let [b0, b1] = halves(b);
    for (x, y) in [(&a0, &b0), (&a0, &b1), (&a1, &b0), (&a1, &b1)] {
        if !apart(x, y, depth - 1, dec)? {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Proves that spans meeting at `a`'s end and `b`'s start share only that
/// point: a direction along which every other control of `a` lies behind
/// the joint and every other control of `b` ahead of it, after halving the
/// ends near the joint as needed.
fn joined(a: &[P2], b: &[P2], depth: u32, dec: &mut Decider) -> Result<bool, Refusal> {
    dec.charge_work(1)?;
    let joint = &a[a.len() - 1];
    let n = a.len();
    let incoming = [&a[n - 1][0] - &a[n - 2][0], &a[n - 1][1] - &a[n - 2][1]];
    let outgoing = [&b[1][0] - &b[0][0], &b[1][1] - &b[0][1]];
    let direction = [&incoming[0] + &outgoing[0], &incoming[1] + &outgoing[1]];
    let along =
        |p: &P2| &(&(&p[0] - &joint[0]) * &direction[0]) + &(&(&p[1] - &joint[1]) * &direction[1]);
    if a[..n - 1]
        .iter()
        .all(|p| along(p).sign() == catallax_numbers::Sign::Negative)
        && b[1..]
            .iter()
            .all(|p| along(p).sign() == catallax_numbers::Sign::Positive)
    {
        return Ok(true);
    }
    if depth == 0 {
        return Ok(false);
    }
    let [a0, a1] = halves(a);
    let [b0, b1] = halves(b);
    Ok(joined(&a1, &b0, depth - 1, dec)?
        && apart(&a0, &b0, SEPARATION_DEPTH, dec)?
        && apart(&a0, &b1, SEPARATION_DEPTH, dec)?
        && apart(&a1, &b1, SEPARATION_DEPTH, dec)?)
}

/// Proves the meridian chain simple: its Bezier spans meet only where they
/// follow each other, the last and the first too in a closed chain. Every
/// control but an open chain's two ends is off the axis, so the chain, with
/// the axis between its ends, bounds one region.
fn simple(
    meridians: &[(usize, Vec<Rational>, Vec<P2>)],
    closed: bool,
    dec: &mut Decider,
) -> Result<(), Refusal> {
    let spans: Vec<Vec<P2>> = meridians
        .iter()
        .flat_map(|(degree, knots, controls)| bezier_spans(*degree, knots, controls))
        .collect();
    let n = spans.len();
    for i in 0..n {
        for j in i + 1..n {
            let proved = if j == i + 1 {
                joined(&spans[i], &spans[j], 12, dec)?
            } else if closed && i == 0 && j == n - 1 {
                joined(&spans[j], &spans[i], 12, dec)?
            } else {
                apart(&spans[i], &spans[j], SEPARATION_DEPTH, dec)?
            };
            if !proved {
                return Err(bad(format!(
                    "the meridian spans {i} and {j} are not proved apart; the chain may cross itself"
                )));
            }
        }
    }
    Ok(())
}

/// Builds the closed shell of a chain of revolved spans. Consecutive spans
/// share their meridian ends exactly; the chain is closed, or both its ends
/// lie on the axis, which closes the meridian there. `sense` relates every
/// face's material normal to its carrier's: the carriers all run their
/// meridians along the chain, so one side of the chain is material.
pub(crate) fn definition(
    name: String,
    pieces: &[Piece],
    sense: Sense,
    dec: &mut Decider,
) -> Result<NumericalDefinition, Refusal> {
    let first = pieces
        .first()
        .ok_or_else(|| bad("a revolution body needs a span"))?;
    let (origin, axis, radial) = first.surface.frame();
    let frame = {
        let axis = rational_vector(axis)?;
        let radial = rational_vector(radial)?;
        let tangential = [
            &(&axis[1] * &radial[2]) - &(&axis[2] * &radial[1]),
            &(&axis[2] * &radial[0]) - &(&axis[0] * &radial[2]),
            &(&axis[0] * &radial[1]) - &(&axis[1] * &radial[0]),
        ];
        Frame {
            origin: rational(origin)?,
            axis,
            radial,
            tangential,
        }
    };
    let mut meridians = Vec::with_capacity(pieces.len());
    for piece in pieces {
        dec.charge_work(1)?;
        let (o, a, r) = piece.surface.frame();
        if rational(o)? != frame.origin
            || rational_vector(a)? != frame.axis
            || rational_vector(r)? != frame.radial
        {
            return Err(bad("the spans of a revolution body share one axis frame"));
        }
        let (degree, knots, controls) = piece.surface.meridian();
        meridians.push((degree, knots.to_vec(), controls));
    }
    let start = |m: &(usize, Vec<Rational>, Vec<[Rational; 2]>)| m.2[0].clone();
    let end =
        |m: &(usize, Vec<Rational>, Vec<[Rational; 2]>)| m.2.last().expect("controls").clone();
    for pair in meridians.windows(2) {
        let joint = end(&pair[0]);
        if joint != start(&pair[1]) {
            return Err(bad("consecutive spans do not share their meridian end"));
        }
        if joint[0].is_zero() {
            return Err(bad("the chain touches the axis between two spans"));
        }
    }
    let chain_start = start(&meridians[0]);
    let chain_end = end(meridians.last().expect("one span"));
    let closed = chain_start == chain_end;
    if !closed && !(chain_start[0].is_zero() && chain_end[0].is_zero()) {
        return Err(bad("an open chain must start and end on the axis"));
    }
    if closed && chain_start[0].is_zero() {
        return Err(bad("a closed chain cannot pass through the axis"));
    }
    if !closed && chain_start == chain_end {
        return Err(bad("the chain's two poles coincide"));
    }
    simple(&meridians, closed, dec)?;
    // Joint j starts span j; the last joint ends the chain.
    let mut joints: Vec<[Rational; 2]> = meridians.iter().map(start).collect();
    if !closed {
        joints.push(chain_end.clone());
    }
    let joint_of = |span: usize, at_end: bool| {
        let j = span + usize::from(at_end);
        if closed { j % pieces.len() } else { j }
    };
    let mut vertices = Vec::with_capacity(joints.len());
    let mut rings = Vec::with_capacity(joints.len());
    let mut edges = Vec::new();
    for (j, [radius, height]) in joints.iter().enumerate() {
        dec.charge_work(1)?;
        vertices.push(NumericalVertex {
            key: format!("{name}:joint{j}"),
            position: frame.at(radius, height),
        });
        rings.push(if radius.is_zero() {
            None
        } else {
            edges.push(NumericalEdge {
                key: format!("{name}:ring{j}"),
                curve: ring(&frame, radius, height, dec)?,
                vertices: [j, j],
                parameters: [Rational::zero(), Rational::one()],
            });
            Some(edges.len() - 1)
        });
    }
    let mut faces = Vec::with_capacity(pieces.len());
    for (k, (piece, (degree, knots, controls))) in pieces.iter().zip(&meridians).enumerate() {
        dec.charge_work(1)?;
        let seam_controls = controls
            .iter()
            .map(|[r, h]| point(&frame.at(r, h)))
            .collect();
        let weights = vec![Real::one(); controls.len()];
        let seam_curve = BSplineCurve::new(*degree, knots.clone(), seam_controls, weights, dec)?;
        let domain = [knots[0].clone(), knots.last().expect("knots").clone()];
        let ends = [joint_of(k, false), joint_of(k, true)];
        edges.push(NumericalEdge {
            key: format!("{}:seam", piece.key),
            curve: Curve::BSpline(seam_curve),
            vertices: ends,
            parameters: domain.clone(),
        });
        let seam = edges.len() - 1;
        let zero = Rational::zero();
        let one = Rational::one();
        let trim =
            |edge: usize, sense: Sense, from: [&Rational; 2], to: [&Rational; 2]| NumericalTrim {
                edge,
                sense,
                uv: [from.map(Clone::clone), to.map(Clone::clone)],
                tag: CopyTag::Independent,
            };
        // Counterclockwise in (u, v): along the seam at v = 0, up the end
        // ring, back along the seam at v = 1, down the start ring. A pole
        // has no ring; the loop closes along its row.
        let mut boundary = vec![trim(
            seam,
            Sense::Same,
            [&domain[0], &zero],
            [&domain[1], &zero],
        )];
        if let Some(ring) = rings[ends[1]] {
            boundary.push(trim(
                ring,
                Sense::Same,
                [&domain[1], &zero],
                [&domain[1], &one],
            ));
        }
        boundary.push(trim(
            seam,
            Sense::Reversed,
            [&domain[1], &one],
            [&domain[0], &one],
        ));
        if let Some(ring) = rings[ends[0]] {
            boundary.push(trim(
                ring,
                Sense::Reversed,
                [&domain[0], &one],
                [&domain[0], &zero],
            ));
        }
        if sense == Sense::Reversed {
            boundary.reverse();
            for trim in &mut boundary {
                trim.uv.swap(0, 1);
                trim.sense = match trim.sense {
                    Sense::Same => Sense::Reversed,
                    Sense::Reversed => Sense::Same,
                };
            }
        }
        faces.push(NumericalFace {
            key: piece.key.clone(),
            surface: Surface::BSpline(SplineSupport::SplineRevolution(piece.surface.clone())),
            sense,
            loops: vec![boundary],
        });
    }
    Ok(NumericalDefinition {
        name,
        vertices,
        edges,
        faces,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use catallax_numbers::with_operation_budget;
    use catallax_recipe::{Recipe, Role};
    use catallax_shapes::{RPoint3, RVector3};
    use catallax_topology::numerical::{NumericalOptions, build};

    fn q(text: &str) -> Rational {
        Rational::parse(text).unwrap()
    }

    /// The exact vase's six walls in profile order and the top disk.
    fn vase(dec: &mut Decider) -> (Vec<Piece>, Sense) {
        let recipe = Recipe::parse(include_str!(
            "../tests/fixtures/bezier-revolution/vase.json"
        ))
        .unwrap();
        let built = crate::evaluate(&recipe, dec).unwrap();
        let model = &built.model;
        let mut walls = Vec::new();
        let mut sense = None;
        for face in model.faces_of_body(built.result) {
            let stored = model.face(face);
            if let Surface::BSpline(SplineSupport::SplineRevolution(span)) =
                model.geom().surface(stored.surface)
            {
                let Role::Side { segment, .. } = &model.face_origins(face)[0].role else {
                    panic!("a wall keeps its side origin")
                };
                walls.push((segment.as_str().to_string(), span.clone()));
                sense = Some(stored.sense);
            }
        }
        walls.sort_by(|a, b| a.0.cmp(&b.0));
        let mut pieces: Vec<Piece> = walls
            .into_iter()
            .map(|(key, surface)| Piece { surface, key })
            .collect();
        let top = SplineRevolution::new(
            1,
            vec![q("0"), q("0"), q("1"), q("1")],
            vec![[q("6"), q("46")], [q("0"), q("46")]],
            RPoint3::new(q("0"), q("0"), q("0")),
            RVector3::new(q("0"), q("1"), q("0")),
            RVector3::new(q("1"), q("0"), q("0")),
            dec,
        )
        .unwrap();
        pieces.push(Piece {
            surface: top,
            key: "top".into(),
        });
        (pieces, sense.unwrap())
    }

    #[test]
    fn revolved_vase_admits_as_a_closed_numerical_solid() {
        let mut dec = Decider::default();
        let (pieces, sense) = vase(&mut dec);
        let definition = definition("vase".into(), &pieces, sense, &mut dec).unwrap();
        assert_eq!(definition.faces.len(), 7);
        let (body, work) = with_operation_budget(200_000_000, || {
            build(
                definition,
                NumericalOptions {
                    tolerance_mm: q("1/100000"),
                    vertex_tolerance_mm: None,
                },
                &mut Decider::default(),
            )
        });
        println!("admission work {}", work.used);
        let body = body.unwrap_or_else(|refusal| panic!("{refusal:?}"));
        println!("{:?}", body.counts());
        let mut dec = Decider::default();
        let (written, work) = with_operation_budget(200_000_000, || {
            catallax_step::numerical::build(
                &body,
                &catallax_step::numerical::NumericalStepOptions::default(),
                &mut dec,
            )
        });
        println!("step work {}", work.used);
        let written = written.unwrap_or_else(|refusal| panic!("{refusal:?}"));
        written
            .check_written(written.bytes(), &mut Decider::default())
            .unwrap_or_else(|refusal| panic!("reread {refusal:?}"));
        if let Ok(path) = std::env::var("CATALLAX_REVOLVED_VASE_STEP") {
            std::fs::write(path, written.bytes()).unwrap();
        }
    }
    fn span(degree: usize, meridian: &[[&str; 2]], key: &str, dec: &mut Decider) -> Piece {
        let knots = std::iter::repeat_n(q("0"), degree + 1)
            .chain(std::iter::repeat_n(q("1"), degree + 1))
            .collect();
        let surface = SplineRevolution::new(
            degree,
            knots,
            meridian.iter().map(|[r, h]| [q(r), q(h)]).collect(),
            RPoint3::new(q("0"), q("0"), q("0")),
            RVector3::new(q("0"), q("1"), q("0")),
            RVector3::new(q("1"), q("0"), q("0")),
            dec,
        )
        .unwrap();
        Piece {
            surface,
            key: key.into(),
        }
    }

    #[test]
    fn a_loop_opens_only_along_a_pole_row() {
        let mut dec = Decider::default();
        let (pieces, sense) = vase(&mut dec);
        let mut definition = definition("vase".into(), &pieces, sense, &mut dec).unwrap();
        // The second wall is a band: shorten its upper ring's trim, which
        // leaves its loop open along a row that is a full circle.
        let face = &mut definition.faces[1];
        let ring = face.loops[0]
            .iter_mut()
            .find(|trim| trim.uv[0][0] == trim.uv[1][0] && trim.uv[0][0] == q("1"))
            .expect("the upper ring");
        let middle = q("1/2");
        if ring.uv[1][1] == q("1") {
            ring.uv[1][1] = middle;
        } else {
            ring.uv[0][1] = middle;
        }
        let refusal = build(
            definition,
            NumericalOptions {
                tolerance_mm: q("1/100000"),
                vertex_tolerance_mm: None,
            },
            &mut dec,
        )
        .unwrap_err();
        assert_eq!(refusal.code, "numerical.invalid-trim");
        assert!(
            refusal.detail.contains("open parameter edge"),
            "{refusal:?}"
        );
    }

    #[test]
    fn a_meridian_chain_that_crosses_itself_refuses() {
        let mut dec = Decider::default();
        // Up from the axis to (4, 2), down to (4, 0), back to the axis at
        // (0, 2): the last span crosses the first at (2, 1).
        let pieces = [
            span(1, &[["0", "0"], ["4", "2"]], "a", &mut dec),
            span(1, &[["4", "2"], ["4", "0"]], "b", &mut dec),
            span(1, &[["4", "0"], ["0", "2"]], "c", &mut dec),
        ];
        let refusal = definition("crossed".into(), &pieces, Sense::Reversed, &mut dec).unwrap_err();
        assert_eq!(refusal.code, "features.revolution-body");
        assert!(refusal.detail.contains("not proved apart"), "{refusal:?}");
    }
}
