//! Opt-in planar numerical edits. Saved definitions replay all checks, never evidence claims.
use std::collections::{BTreeMap, BTreeSet};

use catallax_numbers::{Decider, NumericalRepair, Rational, Refusal, Sign};
use catallax_shapes::{Curve, Line, Plane, Point3, Surface, Vector3};
use catallax_topology::{
    BodyEdit, BodyKind, EdgeUse, Sense, UseCopy,
    numerical::{self, FittedBody, NumericalOptions},
};
use serde_json::{Value, json};

/// A source and ordered edits, separate from exact recipes and checkpoints.
#[derive(Clone, Debug)]
pub struct NumericalRecipe {
    /// What the part is called.
    pub name: String,
    /// Immutable input, before explicit sewing. Its faces are flat, and each use of an
    /// edge states where it starts and ends on the face.
    pub source: BodyEdit,
    /// Explicit `[keeper, removed]` pairs of the source's vertices, by place.
    pub sew: Vec<[usize; 2]>,
    /// Source admission tolerance.
    pub options: NumericalOptions,
    /// Edits in evaluation order.
    pub edits: Vec<NumericalEdit>,
}

/// Controls belong to the edit that uses them; changing them rechecks the whole body.
#[derive(Clone, Debug)]
pub struct NumericalEdit {
    /// Unique nonempty edit identity, used for cut origins.
    pub id: String,
    /// Current tolerance fixed before this edit.
    pub options: NumericalOptions,
    /// The requested edit.
    pub operation: NumericalOperation,
}

/// Finite operations supported by the first planar numerical continuation.
#[derive(Clone, Debug)]
pub enum NumericalOperation {
    /// Change the total size on one coordinate axis, anchored at its lower extent.
    Resize {
        /// Coordinate axis, 0 through 2.
        axis: usize,
        /// Positive total size in millimetres.
        length_mm: Rational,
    },
    /// Remove a half-space from a two-layer straight prism. The cap retains its
    /// source origins and adds this edit's cap origin. No general Boolean claim.
    Cut {
        /// Extrusion axis, 0 through 2.
        axis: usize,
        /// Plane coordinate strictly between the two caps, in millimetres.
        at_mm: Rational,
        /// Keep material below the plane; false keeps material above it.
        keep_lower: bool,
    },
}

/// A checked numerical result and the source/edit definitions needed to replay it.
#[derive(Clone, Debug)]
pub struct NumericalBuilt {
    body: FittedBody,
    repairs: Vec<NumericalRepair>,
    recipe: NumericalRecipe,
    origins: BTreeMap<String, BTreeSet<String>>,
}
impl NumericalBuilt {
    /// Current checked geometry.
    pub fn body(&self) -> &FittedBody {
        &self.body
    }
    /// The vertices that sewing moved.
    pub fn repairs(&self) -> &[NumericalRepair] {
        &self.repairs
    }
    /// Source, sewing pairs, edits and per-stage controls for save/replay.
    pub fn recipe(&self) -> &NumericalRecipe {
        &self.recipe
    }
    /// Source and cut identities for each retained face key.
    pub fn face_origins(&self) -> &BTreeMap<String, BTreeSet<String>> {
        &self.origins
    }
    /// Transactional edit. A refusal returns no partial result and leaves this one intact.
    pub fn edit(&self, edit: NumericalEdit, dec: &mut Decider) -> Result<Self, Refusal> {
        let mut recipe = self.recipe.clone();
        recipe.edits.push(edit);
        crate::evaluate_numerical(&recipe, dec)
    }
}
fn bad(detail: impl Into<String>) -> Refusal {
    Refusal::new("features.numerical-definition", detail)
}
fn unsupported() -> Refusal {
    Refusal::new(
        "features.numerical-unsupported",
        "edit/replay requires rational lines and unit coordinate-axis plane frames; cuts require a two-layer straight prism",
    )
}
fn coordinates(p: &Point3) -> Result<[Rational; 3], Refusal> {
    [&p.x, &p.y, &p.z]
        .map(|v| v.as_rational().ok_or_else(unsupported))
        .into_iter()
        .collect::<Result<Vec<_>, _>>()?
        .try_into()
        .map_err(|_| unsupported())
}
fn vector(v: &Vector3) -> Result<[Rational; 3], Refusal> {
    coordinates(&Point3::new(v.x.clone(), v.y.clone(), v.z.clone()))
}
fn point(p: [Rational; 3]) -> Point3 {
    let [x, y, z] = p;
    Point3::new(x.into(), y.into(), z.into())
}
fn direction(p: [Rational; 3]) -> Vector3 {
    let [x, y, z] = p;
    Vector3::new(x.into(), y.into(), z.into())
}
fn axis_of(v: &[Rational; 3]) -> Result<usize, Refusal> {
    let nonzero: Vec<_> = (0..3).filter(|i| v[*i] != Rational::zero()).collect();
    if nonzero.len() != 1 || v[nonzero[0]].abs() != Rational::one() {
        return Err(unsupported());
    }
    Ok(nonzero[0])
}
fn frame(plane: &Plane) -> Result<([Rational; 3], [Rational; 3]), Refusal> {
    let n = vector(&plane.normal)?;
    let x = vector(&plane.ref_dir)?;
    if axis_of(&n)? == axis_of(&x)? {
        return Err(unsupported());
    }
    let y = [
        &n[1] * &x[2] - &n[2] * &x[1],
        &n[2] * &x[0] - &n[0] * &x[2],
        &n[0] * &x[1] - &n[1] * &x[0],
    ];
    Ok((x, y))
}
fn positions(d: &BodyEdit) -> Result<Vec<[Rational; 3]>, Refusal> {
    (0..d.vertices().len())
        .map(|vertex| d.position(vertex))
        .collect()
}
/// The places of the vertices that the edges end at.
fn used(d: &BodyEdit) -> Result<Vec<[Rational; 3]>, Refusal> {
    let ends: BTreeSet<usize> = (0..d.edges().len())
        .flat_map(|edge| d.edge_ends(edge))
        .collect();
    ends.into_iter().map(|vertex| d.position(vertex)).collect()
}
fn extents(d: &BodyEdit, axis: usize) -> Result<(Rational, Rational), Refusal> {
    if axis >= 3 {
        return Err(bad("axis must be 0, 1 or 2"));
    }
    let places = used(d)?;
    let along = || places.iter().map(|position| &position[axis]);
    let min = along().min().ok_or_else(unsupported)?.clone();
    let max = along().max().ok_or_else(unsupported)?.clone();
    if min == max {
        return Err(unsupported());
    }
    Ok((min, max))
}
fn flat(d: &BodyEdit, face: usize) -> Result<&Plane, Refusal> {
    match d.surface(face) {
        Surface::Plane(plane) => Ok(plane),
        _ => Err(unsupported()),
    }
}
fn prism(
    d: &BodyEdit,
    axis: usize,
    lo: &Rational,
    hi: &Rational,
    dec: &mut Decider,
) -> Result<(), Refusal> {
    for position in used(d)? {
        dec.charge_work(1)?;
        if &position[axis] != lo && &position[axis] != hi {
            return Err(unsupported());
        }
    }
    for edge in 0..d.edges().len() {
        dec.charge_work(1)?;
        let [a, b] = d.edge_ends(edge).map(|end| d.position(end));
        let (a, b) = (a?, b?);
        let Curve::Line(line) = d.curve(edge) else {
            return Err(unsupported());
        };
        let origin = coordinates(&line.origin)?;
        let direction = vector(&line.dir)?;
        if a[axis] != b[axis] {
            if (0..3).any(|i| i != axis && (a[i] != b[i] || direction[i] != Rational::zero())) {
                return Err(unsupported());
            }
        } else if direction[axis] != Rational::zero() {
            return Err(unsupported());
        }
        for (t, endpoint) in d.parameters(edge).into_iter().zip([&a, &b]) {
            dec.charge_work(1)?;
            if &origin[axis] + &(t * &direction[axis]) != endpoint[axis] {
                return Err(unsupported());
            }
        }
    }
    // Exactly two planar caps. Side supports are parallel to the extrusion axis.
    let mut caps = [0, 0];
    for face in 0..d.faces().len() {
        dec.charge_work(1)?;
        let p = flat(d, face)?;
        let n = vector(&p.normal)?;
        if axis_of(&n)? == axis {
            let z = coordinates(&p.origin)?[axis].clone();
            if &z == lo {
                caps[0] += 1;
            } else if &z == hi {
                caps[1] += 1;
            } else {
                return Err(unsupported());
            }
        }
    }
    if caps != [1, 1] {
        return Err(unsupported());
    }
    Ok(())
}
/// The body stretched along one axis, so that `lo` comes to `next_lo` and `hi` to
/// `next_hi`.
fn stretched(
    d: &BodyEdit,
    axis: usize,
    [lo, hi]: [&Rational; 2],
    [next_lo, next_hi]: [&Rational; 2],
    dec: &mut Decider,
) -> Result<BodyEdit, Refusal> {
    let scale = (next_hi - next_lo) / (hi - lo);
    if scale.sign() != Sign::Positive {
        return Err(bad("dimension must remain positive"));
    }
    let map = |mut p: [Rational; 3]| {
        let delta = &p[axis] - lo;
        p[axis] = next_lo + &(&delta * &scale);
        p
    };
    let mut made = BodyEdit::new();
    for (vertex, position) in positions(d)?.into_iter().enumerate() {
        dec.charge_work(1)?;
        made.add_vertex(d.vertex_key(vertex), map(position));
    }
    for edge in 0..d.edges().len() {
        dec.charge_work(1)?;
        let Curve::Line(line) = d.curve(edge) else {
            return Err(unsupported());
        };
        let p = map(coordinates(&line.origin)?);
        let mut v = vector(&line.dir)?;
        v[axis] = &v[axis] * &scale;
        made.add_edge(
            d.edge_key(edge),
            Curve::Line(Line::new(point(p), direction(v), dec)?),
            d.edge_ends(edge),
            d.parameters(edge).map(Clone::clone),
        )?;
    }
    for face in 0..d.faces().len() {
        dec.charge_work(1)?;
        let plane = flat(d, face)?;
        let (x, y) = frame(plane)?;
        let along = [axis_of(&x)? == axis, axis_of(&y)? == axis];
        let surface = Surface::Plane(Plane::new(
            point(map(coordinates(&plane.origin)?)),
            plane.normal.clone(),
            plane.ref_dir.clone(),
            dec,
        )?);
        let mut loops = d.uses(face)?;
        for own in loops.iter_mut().flatten() {
            dec.charge_work(1)?;
            let UseCopy::Straight(ends) = &mut own.copy else {
                continue;
            };
            for uv in ends {
                catallax_numbers::tick();
                for i in 0..2 {
                    if along[i] {
                        uv[i] = &uv[i] * &scale;
                    }
                }
            }
        }
        let origins = d.origins(face).to_vec();
        made.add_face(d.face_key(face), surface, d.sense(face), &loops, origins)?;
    }
    Ok(made)
}

pub(crate) fn evaluate(
    recipe: &NumericalRecipe,
    dec: &mut Decider,
) -> Result<NumericalBuilt, Refusal> {
    let mut ids = BTreeSet::new();
    for edit in &recipe.edits {
        dec.charge_work(1)?;
        if edit.id.trim().is_empty() || !ids.insert(&edit.id) {
            return Err(bad("edit IDs must be nonempty and unique"));
        }
    }
    let (mut d, repairs) = if recipe.sew.is_empty() {
        (recipe.source.clone(), Vec::new())
    } else {
        let within = &recipe.options.tolerance_mm;
        numerical::sewn(&recipe.source, &recipe.sew, within, dec)?
    };
    let shells = d.solid_shells(dec)?;
    let measured = |d: &BodyEdit, options: &NumericalOptions, dec: &mut Decider| {
        FittedBody::measured(d.clone(), BodyKind::Solid, &shells, options.clone(), dec)
    };
    let mut body = measured(&d, &recipe.options, dec)?;
    let mut origins: BTreeMap<String, BTreeSet<String>> = (0..d.faces().len())
        .map(|face| {
            let key = d.face_key(face);
            let source = format!("source:{}/{key}", recipe.name);
            (key.to_owned(), BTreeSet::from([source]))
        })
        .collect();
    for edit in &recipe.edits {
        let (axis, next_lo, next_hi) = match &edit.operation {
            NumericalOperation::Resize { axis, length_mm } => {
                let (lo, _) = extents(&d, *axis)?;
                (*axis, lo.clone(), &lo + length_mm)
            }
            NumericalOperation::Cut {
                axis,
                at_mm,
                keep_lower,
            } => {
                let (lo, hi) = extents(&d, *axis)?;
                prism(&d, *axis, &lo, &hi, dec)?;
                if at_mm <= &lo || at_mm >= &hi {
                    return Err(bad("cut must lie strictly between the prism caps"));
                }
                for face in 0..d.faces().len() {
                    dec.charge_work(1)?;
                    let p = flat(&d, face)?;
                    if axis_of(&vector(&p.normal)?)? == *axis
                        && coordinates(&p.origin)?[*axis]
                            == if *keep_lower { hi.clone() } else { lo.clone() }
                    {
                        origins
                            .get_mut(d.face_key(face))
                            .expect("retained key")
                            .insert(format!("edit:{}/cap", edit.id));
                    }
                }
                if *keep_lower {
                    (*axis, lo, at_mm.clone())
                } else {
                    (*axis, at_mm.clone(), hi)
                }
            }
        };
        let (lo, hi) = extents(&d, axis)?;
        d = stretched(&d, axis, [&lo, &hi], [&next_lo, &next_hi], dec)?;
        body = measured(&d, &edit.options, dec)?;
    }
    Ok(NumericalBuilt {
        body,
        repairs,
        recipe: recipe.clone(),
        origins,
    })
}

fn q(value: &Value) -> Result<Rational, Refusal> {
    Rational::parse(
        value
            .as_str()
            .ok_or_else(|| bad("numbers must be strings"))?,
    )
    .map_err(|_| bad("invalid rational"))
}
fn array<const N: usize>(value: &Value) -> Result<[Rational; N], Refusal> {
    let values = value
        .as_array()
        .ok_or_else(|| bad("expected number array"))?;
    if values.len() != N {
        return Err(bad("wrong array length"));
    }
    values
        .iter()
        .map(q)
        .collect::<Result<Vec<_>, _>>()?
        .try_into()
        .map_err(|_| bad("wrong array length"))
}
fn list(value: &Value) -> Result<&[Value], Refusal> {
    value
        .as_array()
        .map(Vec::as_slice)
        .ok_or_else(|| bad("expected array"))
}
fn text(value: &Value) -> Result<String, Refusal> {
    value
        .as_str()
        .map(str::to_owned)
        .ok_or_else(|| bad("expected string"))
}
fn index(value: &Value) -> Result<usize, Refusal> {
    value
        .as_u64()
        .and_then(|i| usize::try_from(i).ok())
        .ok_or_else(|| bad("expected index"))
}
fn sense(value: &Value) -> Result<Sense, Refusal> {
    match value.as_str() {
        Some("same") => Ok(Sense::Same),
        Some("reversed") => Ok(Sense::Reversed),
        _ => Err(bad("invalid sense")),
    }
}
fn sense_text(s: Sense) -> &'static str {
    if s == Sense::Same { "same" } else { "reversed" }
}
fn strings<const N: usize>(a: &[Rational; N]) -> [String; N] {
    a.each_ref().map(ToString::to_string)
}

impl NumericalRecipe {
    /// Save source and edit definitions as `catallax-numerical-recipe/1`.
    /// Evidence is recomputed on replay. Unsupported carriers refuse before output.
    pub fn to_json(&self) -> Result<String, Refusal> {
        let d = &self.source;
        let places = positions(d)?;
        let vertices: Vec<_> = places
            .iter()
            .enumerate()
            .map(|(at, place)| json!({"key":d.vertex_key(at),"position":strings(place)}))
            .collect();
        let mut edges = Vec::new();
        for edge in 0..d.edges().len() {
            let Curve::Line(l) = d.curve(edge) else {
                return Err(unsupported());
            };
            edges.push(
                json!({"key":d.edge_key(edge),"origin":strings(&coordinates(&l.origin)?),
                "direction":strings(&vector(&l.dir)?),"vertices":d.edge_ends(edge),
                "parameters":d.parameters(edge).map(ToString::to_string)}),
            );
        }
        let mut faces = Vec::new();
        for face in 0..d.faces().len() {
            let p = flat(d, face)?;
            frame(p)?;
            let mut loops = Vec::new();
            for row in d.uses(face)? {
                let mut boundary = Vec::new();
                for own in row {
                    catallax_numbers::tick();
                    let UseCopy::Straight(ends) = &own.copy else {
                        return Err(unsupported());
                    };
                    boundary.push(json!({"edge":own.edge,"sense":sense_text(own.sense),
                        "uv":ends.each_ref().map(strings)}));
                }
                loops.push(boundary);
            }
            faces.push(
                json!({"key":d.face_key(face),"origin":strings(&coordinates(&p.origin)?),
                "normal":strings(&vector(&p.normal)?),"reference":strings(&vector(&p.ref_dir)?),
                "sense":sense_text(d.sense(face)),"loops":loops}),
            );
        }
        let edits: Vec<_> = self.edits.iter().map(|e| {
            let operation = match &e.operation {
                NumericalOperation::Resize {axis,length_mm} => json!({"kind":"resize","axis":axis,"length_mm":length_mm.to_string()}),
                NumericalOperation::Cut {axis,at_mm,keep_lower} => json!({"kind":"cut","axis":axis,"at_mm":at_mm.to_string(),"keep_lower":keep_lower}),
            };
            json!({"id":e.id,"tolerance_mm":e.options.tolerance_mm.to_string(),"operation":operation})
        }).collect();
        Ok(json!({"format":"catallax-numerical-recipe/1","source":{"name":self.name,"vertices":vertices,"edges":edges,"faces":faces},"sew":self.sew,"tolerance_mm":self.options.tolerance_mm.to_string(),"edits":edits}).to_string())
    }
    /// Parse generating data only. Call `evaluate_numerical` to admit it under a
    /// shared request allowance. Saved check claims are never accepted as evidence.
    pub fn parse(input: &str, dec: &mut Decider) -> Result<Self, Refusal> {
        dec.charge_work(u64::try_from(input.len()).unwrap_or(u64::MAX))?;
        let v: Value = serde_json::from_str(input).map_err(|e| bad(e.to_string()))?;
        if v["format"] != "catallax-numerical-recipe/1" {
            return Err(bad("unsupported numerical recipe format"));
        }
        let source = &v["source"];
        let mut body = BodyEdit::new();
        for x in list(&source["vertices"])? {
            dec.charge_work(1)?;
            body.add_vertex(&text(&x["key"])?, array(&x["position"])?);
        }
        for x in list(&source["edges"])? {
            dec.charge_work(1)?;
            let ends = list(&x["vertices"])?;
            if ends.len() != 2 {
                return Err(bad("edge needs two vertices"));
            }
            let line = Line::new(
                point(array(&x["origin"])?),
                direction(array(&x["direction"])?),
                dec,
            )?;
            body.add_edge(
                &text(&x["key"])?,
                Curve::Line(line),
                [index(&ends[0])?, index(&ends[1])?],
                array(&x["parameters"])?,
            )?;
        }
        for x in list(&source["faces"])? {
            dec.charge_work(1)?;
            let mut loops = Vec::new();
            for b in list(&x["loops"])? {
                let mut boundary = Vec::new();
                for t in list(b)? {
                    dec.charge_work(1)?;
                    let uv = list(&t["uv"])?;
                    if uv.len() != 2 {
                        return Err(bad("trim needs two endpoints"));
                    }
                    let ends = [array(&uv[0])?, array(&uv[1])?];
                    boundary.push(EdgeUse::new(
                        index(&t["edge"])?,
                        sense(&t["sense"])?,
                        UseCopy::Straight(ends),
                    ));
                }
                loops.push(boundary);
            }
            let plane = Plane::new(
                point(array(&x["origin"])?),
                direction(array(&x["normal"])?),
                direction(array(&x["reference"])?),
                dec,
            )?;
            body.add_face(
                &text(&x["key"])?,
                Surface::Plane(plane),
                sense(&x["sense"])?,
                &loops,
                Vec::new(),
            )?;
        }
        let mut sew = Vec::new();
        for pair in list(&v["sew"])? {
            dec.charge_work(1)?;
            let pair = list(pair)?;
            if pair.len() != 2 {
                return Err(bad("sewing needs two indices"));
            }
            sew.push([index(&pair[0])?, index(&pair[1])?]);
        }
        let mut edits = Vec::new();
        for e in list(&v["edits"])? {
            dec.charge_work(1)?;
            let op = &e["operation"];
            let axis = index(&op["axis"])?;
            let operation = match op["kind"].as_str() {
                Some("resize") => NumericalOperation::Resize {
                    axis,
                    length_mm: q(&op["length_mm"])?,
                },
                Some("cut") => NumericalOperation::Cut {
                    axis,
                    at_mm: q(&op["at_mm"])?,
                    keep_lower: op["keep_lower"]
                        .as_bool()
                        .ok_or_else(|| bad("expected keep_lower boolean"))?,
                },
                _ => return Err(bad("unsupported numerical edit")),
            };
            edits.push(NumericalEdit {
                id: text(&e["id"])?,
                options: NumericalOptions {
                    tolerance_mm: q(&e["tolerance_mm"])?,
                    vertex_tolerance_mm: None,
                },
                operation,
            });
        }
        Ok(Self {
            name: text(&source["name"])?,
            source: body,
            sew,
            options: NumericalOptions {
                tolerance_mm: q(&v["tolerance_mm"])?,
                vertex_tolerance_mm: None,
            },
            edits,
        })
    }
}
