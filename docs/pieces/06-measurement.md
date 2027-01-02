# Piece 6: measurement (`catallax-measure`)

Status: complete for blind test writing and blind building.

This is the input the test writer and the creator get, together with `docs/DESIGN.md`, `docs/ARCHITECTURE.md` and the descriptions of pieces 1 to 5 in `docs/pieces/`. This piece reads piece 3's `Model`, evaluates piece 2's surface parametrisations and piece 4's traces, and uses piece 1's `Ball` arithmetic, outcomes and marks. Bounds reuse piece 5's exact trimmed-face classifier on a private copy of the model.

## Approved algebraic-definition migration

The 2026-10-22 architecture decision widens surface constants, frame transformations and curve forms to `Real`. Compile exact expressions into the existing certified integration path; coefficient enclosures contribute to every remainder and property bound. Keep the rational path and public `Accuracy`, `Enclosure` and mass-property interfaces unchanged. No conversion to rational approximations is permitted inside a proof.

Add elliptic-cylinder support using piece 2's chart and derivatives. Its area density is `sqrt(major_sq sin(u)^2 + minor_sq cos(u)^2)`; compute its perimeter as a certified integral, without adding transcendental nodes to `Real`. Integrate over the actual oblique cap/edge trims. For an extruded planar region of area `A`, use `A * abs(v . n)` as an independent volume check, where `v` is the exact sweep vector and `n` the unit profile normal. A full right elliptic cylinder provides the independent volume check `pi * sqrt(major_sq * minor_sq) * h`.

Use certified closure and finite conic traces from piece 4. A parabola or hyperbola support is unbounded but a solid's face/edge domain is bounded; integrate that domain. Preserve seam and singularity treatment. Add algebraic placement invariance, open-conic trims and oblique circular extrusions to the independent tests before claiming feature coverage. Existing budget and accuracy failure policies remain unchanged and remain separate from PRD completion.

## Original-target properties of certified offset prisms

`elliptic_offset_prism_mass_properties(definition, axial, accuracy, dec)` and
`elliptic_offset_prism_volume_area_centroid(...)` integrate the retained
`EllipticOffsetDefinition` and exact axial interval. They measure the nominal
product solid, not its fitted B-spline carrier or display mesh. The three-
property path does not compute inertia. An empty interval denotes empty
material; nonregular inward profiles refuse.

The existing validated Taylor integrator encloses the exact principal-quarter
normal-offset trace. Reflection symmetry supplies the whole profile; Green's
formula supplies its area and second moments, and the trace speed supplies
perimeter. Product-solid formulas give volume, total cap/side area, centroid
and centroidal unit-density inertia in the original exact frame, then transport
the tensor to model axes. No sampled fit or floating-point quadrature result
becomes a property enclosure.

These definition-level APIs do not themselves validate a body certificate.
`CertifiedApplicationBody` binds them to a verified immutable body and target.
Requested property widths stay independent of the carrier's local tolerance;
the carrier error is not added to make a nominal-property request pass.
Library accuracy marks retain their existing meaning; the opt-in manifest/4
consumer reports `measure.accuracy-not-reached` rather than claiming a requested
width it did not achieve.


## What this piece is for

Piece 6 computes body mass properties, face areas and centroids, edge lengths and half-arc-length points, and body and face axis-aligned bounds. Results are proven enclosures with exact rational ends for the geometry as built.
[The weight of any closed solid](#the-weight-of-any-closed-solid) is the exception: it takes solids that are not exact too, and states an error without a proof. `mass_properties`, `volume_area_centroid`, `volume`, `area`, `centroid` and `inertia` of a solid that stores a tolerance come from there, and so do those of a loft that was cut, whose walls no proof here reads. The proof would take its edges to lie on its faces, which they need not. Each such number is marked `measure.within-a-tolerance`, with its width as the bound.
Everything else works from exact definitions only: the surfaces' parametrisations and their derivatives (piece 2), the certified traces of edge arcs (piece 4), and `Ball` enclosures of `pi` and elementary functions (piece 1). It never measures a mesh or a sample.

## Number types

| What | Type | Meaning |
| --- | --- | --- |
| Results | `Enclosure { lo, hi }`, both `Rational` | `lo <= true value <= hi`, proven |
| Requested accuracy | `Accuracy { relative, absolute }`, both `Rational` | The width asked for |
| Work inside the computation | `Ball` | Proven enclosures at a working precision this piece chooses |
| Parameter values, angles | `Ball` | Caches for integration; never a decision |

## What it measures

For a body `b` and its material `M` (the closure of the open set its shells bound, piece 5):

- **volume**: the volume of `M`;
- **area**: the sum of the areas of the faces of `b`, each counted once, in `faces_of_body` order;
- **centre of mass**: `(1 / volume) * integral of p over M`, the centroid of uniform density;
- **inertia**: the unit-density tensor about the centroid `c`, with diagonal entry `integral ((p_j-c_j)^2 + (p_k-c_k)^2)` and off-diagonal entry `-integral (p_i-c_i)(p_j-c_j)`, expressed in model axes and length units to the fifth power;
- **face area and centroid**: area and first area moments of the part of the surface inside its loops;
- **edge length and midpoint**: trimmed arc length and its half-arc-length point;
- **straight edge pairs**: the minimum distance between two closed finite line segments, the distance between their midpoints, and a proven parallel or perpendicular direction angle;
- **face and edge pairs**: the minimum distance between two closed trimmed faces or edges on planes, cylinders, cones, spheres, ring tori, lines and circles, the distance between their centres, and the acute angle between their axes or normals;
- **bounds**: inclusive axis-aligned limits for the exact body or face, without display padding.

The model-based APIs below measure the body as built. When that body carries marks (it was built through not-exact decisions), the enclosures are proven for that body, which may differ from the true answer within those marks (`JUDGE-INTERFACE.md`, ND10). This piece does not add the body's marks to its answer; they stay on the body, and the front end reports both. The certified-prism APIs above instead measure the explicitly retained original target and keep its represented-model error separate.

An `Empty` body has volume and area exactly 0 (`lo = hi = 0`), centroid `None` and inertia `None`.
A `Solid` body whose faces lie on planes, circular or elliptic cylinders, cones, spheres or tori, and whose edges lie on curves that piece 4 can trace, is measured. See [fitted rolling-envelope blends](#fitted-rolling-envelope-blends) for coverage of fitted bodies. Uncovered surfaces return `measure.unsupported-surface`.

## Rules

1. **Containment.** Every result encloses the true value: `lo <= value <= hi`. A true value outside its enclosure is a wrong proven answer (DESIGN.md, R2).
2. **Accuracy.** `Accuracy { relative, absolute }` asks for a width `hi - lo` of at most `max(relative * m, absolute)`, where `m` is the smaller of `|lo|` and `|hi|` when `lo` and `hi` have the same sign, and 0 otherwise. The default is `relative = 10^-12`, `absolute = 10^-30`. A centre of mass is one vector and an inertia one tensor, and one of their numbers may be zero. So `m` for each coordinate is the larger of its own and the size of the whole: the largest coordinate plus a length no longer than the solid is wide, and the largest entry of the tensor. A turn of the solid then changes nothing. A `relative` of 0 leaves `absolute` alone.
3. **When the budget does not allow it.** The answer is still a proven enclosure, only wider, and it carries one mark per property that missed its width: code `measure.accuracy-not-reached`, kind `BoundKind::Value`, bound the width reached. `mass_properties` adds at most four marks, in the order volume, area, centroid, inertia. Centroid and inertia each contribute one mark with the largest entry width if any entry missed its target. An enclosure wider than the box of the body or face allows is not an answer: a volume wider than the box's volume, an area wider than the area of the box's six sides, or a centre wider than its longest side. Such a property is refused with `measure.budget-exhausted`, which states both numbers.
4. **Exact results.** The enclosure has `lo == hi` in exactly these cases, where the property is rational and the computation can be done in rationals:
   - the volume, centroid and inertia of a body whose faces are all planes and whose vertices are all `Explicit` rational points;
   - the area of such a body when every plane's `normal` has a rational length (true for every posed block, since rotations keep the unit normals unit).
   Every other enclosure, including those of piece 5's planar results whose vertices are meeting points, has `lo < hi` or, by chance, `lo == hi`; tests check containment, not `lo < hi`.
5. **Centroid.** `None` exactly when the body is `Empty`. For a `Solid` body the volume enclosure must exclude zero before dividing; this piece refines it until it does, ignoring the `absolute` floor for that purpose. When the budget runs out first, the answer is refused with `measure.centroid-not-separated`.
6. **Determinism.** The same body, accuracy and policy give the same enclosure ends on every machine and every run (DESIGN.md, R10).

## Budgets and the deadline

This piece's arithmetic is `Ball` arithmetic, which piece 1 does not count. It counts its own work the same way on every machine: one `Ball` operation at working precision `p` costs `ceil(p / 64)^2` units. It never uses more than `policy().max_precision_bits` bits or more than `policy().max_work` units on one property, where `policy()` is the `Decider`'s. Exact rational arithmetic is not counted. Whether the `Ball` operations inside piece 4's `TracePiece` methods count is the creator's choice; tests do not measure the count. When the next refinement would pass either limit, it stops and returns the enclosure reached with the mark of rule 3. When no enclosure was reached at all (for example under `max_work = 0` for a property that needs `Ball` operations), that property is refused with `measure.budget-exhausted`.

The exact quantities it needs from other pieces (vertex positions through `GeomStore::enclose_point`, arcs through piece 4's `trace`) go through the `Decider`, which counts them and refuses them after the deadline. So after the deadline a measurement refuses with `numbers.deadline` at its first such call, and one that needs none (a block with `Explicit` vertices, a builder sphere, whose properties need only `Ball::pi`) may answer as usual (ARCHITECTURE.md, "The time budget").

Round `n` of the Taylor rounds cuts every piece of a trace into `2^n` equal panels. Where all faces are planes, cylinders and cones, and else along the edges of a cone on such faces, the panels are halved one by one instead: the first round takes each piece as one panel, and the rounds after it keep the value of every panel and halve only those within a factor 256 of the widest one, until the widest is less than a thousandth of the relative accuracy asked for, against what the panels sum to, and 2^-20 less in each round after that. An edge that passes close by the apex of a cone bends there over a stretch a thousand times shorter than the rest, and equal panels would spend the whole budget on its smooth part.

Inertia uses the radial divergence field `F = p p_i p_j / 5` for each raw second moment, since `div F = p_i p_j`. For a body without fitted blends, the six scalar refinements each receive one sixth of the tensor's Ball-work allowance. Exact planar moments use rational triangle integrals. Curved moments use the same analytic forms, whole-surface corrections and certified quadrature as volume and centroid. The centroid enclosure's midpoint supplies a translated integration frame. Interval parallel-axis subtraction retains its uncertainty. A missed final tensor width produces the inertia accuracy mark.

## How the integrals may be computed

The method is the creator's choice, within the rules above. A method that fits the definitions:

1. By the divergence theorem, the volume is `(1/3)` times the sum over faces of the integral of `p . n` (with `n` the outward unit normal: the surface normal times the face's sense), and the first moments are `(1/2)` times the sums of the integrals of `p_i^2 n_i`.
2. Each face integral is an integral over the face's region of the surface's `(u, v)` domain, with the area element `|dS/du x dS/dv|` from piece 2's `derivatives`. By Stokes's theorem on the surface, it equals the integral, around the face's loops, of a 1-form whose exterior derivative is the integrand. For the analytic surfaces such 1-forms have closed forms.
3. Each loop integral is a sum over coedges of integrals along piece 4's traces of the edge arcs, in the coedge's direction. Validated quadrature over each trace piece uses `taylor` enclosures: a Taylor expansion of the integrand on a sub-range, integrated term by term, plus a proven remainder from the highest-order enclosure over the whole sub-range.

Two traps decide whether such a method is right:

- **Seams.** The angle parameter `u` of a cylinder, cone, sphere or torus jumps by `2 pi` at the seam (piece 2, `parameters_of`). A 1-form must be single-valued on the surface: use `du`, which is defined everywhere off the axis or poles, and never `u` itself, or add the seam's jump explicitly. A cylinder band whose loops are two rings has no edge on the seam at all, and its area must still come out as `2 pi r h`.
- **Poles and apexes.** At a sphere's poles, a cone's apex and on a cylinder's axis, `u` is undefined, so a 1-form built on `du` is singular there. A face that contains a pole (a whole sphere, a hemisphere, a sphere cap) needs the limit term of a small circle around the pole; a cone face with a vertex loop at the apex needs the same at the apex.

"Along the seam" regression poses test exactly these traps: faces whose edges lie on a seam, or cross it, or pass through a pole.

Complete torus parallel circles use the exact Fourier mean of the boundary form over the azimuth, rather than traced quadrature around a full period. On a certified cone generator through the apex, `q × dq = 0` makes all five boundary forms identically zero; so a generator needs no quadrature. The forms are written in `q × dq`, never over the height above the apex, so a boundary that passes close by the apex keeps its digits. Neither path substitutes a sampled integral or drops a nonzero boundary term.

### Finite distance-feature trims

Offset, shell, thicken and rounded-face property requests first retain the
existing integral paths. Additional exact antiderivatives recover rational
carrier constants from algebraic construction definitions through
`Decider::rational_value`. This includes square-root normalizations of rational
frames; it never replaces an irrational value with an approximate rational.

Polynomial boundary forms on these line, circle and ellipse carriers integrate
exactly at rational or algebraic trim endpoints. Only certified endpoint and
swept-angle enclosures contribute numerical width. The complete oriented
boundary is required. A spherical gauge's denominator must stay positive on
each closed integration arc, even when its numerator is zero.

Torus faces with one four-circle meridian/parallel rectangle, such as a rounded
arc edge, use products of exact trigonometric antiderivatives. The supports, constant-angle
edges, opposite traversal directions and swept-angle branches are certified
from their definitions, not sampled. This includes long arcs and rectangles
crossing parameter seams. The existing whole-torus correction retains the
complement region and reversed material sense. Other finite distance trims retain
the typed refusal, and other torus trims use the boundary form.

Finite curved distance faces without a complete supported antiderivative retain
`measure.budget-exhausted`. Surface incidence and distance certificates do not
stand in for a property integral. The work allowance, accuracy, centroid
separation and inertia parallel-axis rules above are unchanged.


## How this piece uses the earlier pieces

- **Outcomes.** Every function returns `Answered`. Refusals from geometry, tracing and exact trim membership pass through unchanged.
- **Budgets.** As stated above. This piece never creates a `Decider` or a policy.
- **Facts.** Integral measurements read no facts and record none. Bounds delegate exact trim predicates to piece 5 on a private model copy; the caller's facts remain unchanged.
- **Marks.** `measure.accuracy-not-reached`, and `measure.within-a-tolerance` for a weight that is measured and not proved, built with `Mark::new`. A `trace` from piece 4 never carries marks.
- **Geometry.** Surface points and derivatives from piece 2's `Surface::evaluate` and `derivatives`; parameters of edge points from `parameters_of` when a method needs them; arcs from piece 4's `trace` with the coedge's edge and its `start` and `end` vertices' points (a ring edge is traced with `None, None`); vertex-loop points from `GeomStore::enclose_point`.

## Refusal codes

| Code | When |
| --- | --- |
| `measure.not-solid` | the body's kind is neither `Solid` nor `Empty` (piece 3 has no such kind yet, so no test reaches it) |
| `measure.unsupported-surface` | a face's surface kind this piece does not measure; an entity pair measures only planes, cylinders, cones, spheres and ring tori |
| `measure.centroid-not-separated` | the normalizing volume or face area enclosure could not be separated from zero |
| `measure.budget-exhausted` | no enclosure of a property was reached within the budget, or only one wider than the box of the body or face allows |
| `measure.bounds-not-separated` | an exact extrema ordering or membership predicate is unresolved |
| `measure.unbounded-face` | a face or edge has no finite trimmed extrema |
| `measure.unsupported-curve` | a future curve kind has no extrema definition, an edge pair names an edge that is not a finite straight line, or an entity pair names an edge that is neither a finite straight line nor a circle |
| `measure.irrational-endpoint` | an edge pair names a line edge whose ends are not exact rationals |
| `measure.degenerate-edge` | an edge pair names a line edge whose ends coincide |
| `measure.angle-domain` | an edge-pair direction angle is neither proven parallel nor proven perpendicular, or an entity-pair angle names a sphere |
| `measure.distance-uncovered` | an entity-pair minimum distance meets two strata with no closed form whose boxes cannot rule them out |
| `measure.centre-domain` | an entity-pair centre distance names a line or plane that meets a plane |
| `measure.nonplanar-face` | a parallel planar face distance names a curved face |
| `measure.nonparallel-faces` | a parallel planar face distance names planes that are not parallel |
| `measure.irrational-plane` | a parallel planar face distance names a plane without an exact rational frame |

Refusals of pieces 1, 2, 4 and the reused piece 5 trim classifier pass through unchanged.

## Programming errors

These may panic. None can come from a question file:

- a `BodyId`, `FaceId` or `EdgeId` from another model, or out of range;
- a body that fails `Model::check`;
- an `Accuracy` with a negative part.

## Exact public interface

The crate re-exports these types at its root. Everything listed is `pub`; fields not listed are private. The compiled crate in `crates/catallax-measure` is authoritative if a signature listing becomes stale; update this contract with any API change.

```rust
#[derive(Clone, PartialEq, Eq, Hash, Debug)]
pub struct Enclosure { pub lo: Rational, pub hi: Rational }
impl Enclosure {
    pub fn width(&self) -> Rational;                  // hi - lo
    pub fn contains(&self, value: &Rational) -> bool; // lo <= value <= hi
    pub fn is_exact(&self) -> bool;                   // lo == hi
}
#[derive(Clone, PartialEq, Eq, Hash, Debug)]
pub struct Accuracy { pub relative: Rational, pub absolute: Rational }
// Accuracy: Default (relative 10^-12, absolute 10^-30)
impl Accuracy {
    pub fn allowed_width(&self, enclosure: &Enclosure) -> Rational;
    pub fn of_centre(&self, centre: &[Enclosure; 3], volume: &Enclosure) -> Accuracy;
    pub fn of_tensor(&self, tensor: &InertiaTensor) -> Accuracy;
}
pub type InertiaTensor = [[Enclosure; 3]; 3];
#[derive(Clone, PartialEq, Eq, Hash, Debug)]
pub struct MassProperties { pub volume: Enclosure, pub area: Enclosure, pub centroid: Option<[Enclosure; 3]>, pub inertia: Option<InertiaTensor> }
#[derive(Clone, PartialEq, Eq, Hash, Debug)]
pub struct VolumeAreaCentroid { pub volume: Enclosure, pub area: Enclosure, pub centroid: Option<[Enclosure; 3]> }

pub fn mass_properties(model: &Model, body: BodyId, accuracy: &Accuracy, dec: &mut Decider) -> Answered<MassProperties>;
pub fn volume_area_centroid(model: &Model, body: BodyId, accuracy: &Accuracy, dec: &mut Decider) -> Answered<VolumeAreaCentroid>;
pub fn centroid(model: &Model, body: BodyId, accuracy: &Accuracy, dec: &mut Decider) -> Answered<Option<[Enclosure; 3]>>;
pub fn inertia(model: &Model, body: BodyId, accuracy: &Accuracy, dec: &mut Decider) -> Answered<Option<InertiaTensor>>;
pub fn volume(model: &Model, body: BodyId, accuracy: &Accuracy, dec: &mut Decider) -> Answered<Enclosure>;
pub fn area(model: &Model, body: BodyId, accuracy: &Accuracy, dec: &mut Decider) -> Answered<Enclosure>;
pub fn face_area(model: &Model, face: FaceId, accuracy: &Accuracy, dec: &mut Decider) -> Answered<Enclosure>;
pub fn face_centroid(model: &Model, face: FaceId, accuracy: &Accuracy, dec: &mut Decider) -> Answered<[Enclosure; 3]>;
pub fn edge_length(model: &Model, edge: EdgeId, accuracy: &Accuracy, dec: &mut Decider) -> Answered<Enclosure>;
pub fn edge_midpoint(model: &Model, edge: EdgeId, accuracy: &Accuracy, dec: &mut Decider) -> Answered<[Enclosure; 3]>;
#[derive(Clone, Copy, PartialEq, Eq, Hash, Debug)]
pub enum EdgePairRequest { MinimumDistance, MidpointDistance, DirectionAngleDegrees }
pub fn edge_pair(model: &Model, a: EdgeId, b: EdgeId, request: EdgePairRequest, accuracy: &Accuracy, dec: &mut Decider) -> Answered<Enclosure>;
#[derive(Clone, Copy, PartialEq, Eq, Hash, Debug)]
pub enum PairEntity { Face(FaceId), Edge(EdgeId) }
#[derive(Clone, Copy, PartialEq, Eq, Hash, Debug)]
pub enum PairRequest { MinimumDistance, CentreDistance, AngleDegrees }
pub fn entity_pair(model: &Model, a: PairEntity, b: PairEntity, request: PairRequest, accuracy: &Accuracy, dec: &mut Decider) -> Answered<Enclosure>;
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct BoundingBox { pub min: [Rational; 3], pub max: [Rational; 3] }
pub fn bounding_box(model: &Model, body: BodyId, accuracy: &Accuracy, dec: &mut Decider) -> Answered<Option<BoundingBox>>;
pub fn face_bounding_box(model: &Model, face: FaceId, accuracy: &Accuracy, dec: &mut Decider) -> Answered<BoundingBox>;
```

`volume`, `area`, `volume_area_centroid` and `mass_properties` give the same volume and area enclosures for the same body, accuracy and fresh `Decider`. `volume_area_centroid` retains the original three-property computation without requesting inertia. `mass_properties` requests all four properties. Application builds do not measure automatically; `ApplicationBody::mass_properties` and `ApplicationBody::inertia` borrow an already built result.

### Face, edge and bounds queries

`face_centroid` divides the surface's first area moments by its area, independent
of material orientation. Rational polygonal faces use exact triangle moments.
Curved faces use boundary forms, including the sphere pole and torus holonomy
corrections used by body measurement. Area must exclude zero before division.

`edge_length` measures the trimmed arc. `edge_midpoint` is its half-arc-length
point, not the average of endpoints or a parameter midpoint. Closed edges start
at their vertex, or at the carrier seam when vertexless. Lines and whole circles
have direct formulas. Other arcs use certified speed quadrature; midpoint panels
enclose every parameter interval whose cumulative length can contain half the
total. Budget exhaustion retains the last proven length or midpoint enclosure
with its accuracy mark.

`edge_pair` reads one scalar from two finite straight edges: line carriers with
two vertices whose positions are exact rationals and differ. Minimum distance
minimizes over both closed parameter intervals with exact rational arithmetic,
so parallel, skew, touching and endpoint-clamped pairs are answered alike.
Midpoint distance joins the two `edge_midpoint` points. Both distances take one
square root of an exact rational square: zero and rational roots stay exact,
otherwise an outward enclosure of nonzero width, at up to 256 bits, carries the ordinary
accuracy mark when wider than requested. The direction angle is unoriented: an
exact zero cross product answers 0 degrees, an exact zero dot product 90, and
reversing either edge changes neither. Other angles refuse. Each request
first checks the operation allowance and deadline. A circle or other curve, or
a line without two vertices, refuses `measure.unsupported-curve`; inexact ends
refuse `measure.irrational-endpoint`; equal ends refuse `measure.degenerate-edge`.

`entity_pair` reads one scalar from two faces or edges of one checked body.
Faces lie on planes, cylinders, cones, spheres or ring tori; edges are finite
straight lines or circles, whole or as arcs. Other carriers refuse
`measure.unsupported-surface` and other curves `measure.unsupported-curve`.

Minimum distance ranges over both closed trimmed entities. A face is the union
of its open interior, its open boundary edges and its vertices; an edge is its
open interior and its vertices. Each of these strata lies on a carrier at a
constant offset from a core: a cylinder from its axis, a sphere from its
centre, a torus from its core circle, and planes, cones, edges and vertices
from themselves. The minimum is attained on some pair of strata where the
distance restricted to them is stationary, so it lies on a common normal
through a stationary pair of their cores, moved by each offset. Closed forms
give every stationary pair of point, line, plane, circle and cone cores where
this piece has them; one-parameter sets of pairs with one distance, such as
parallel axes, are probed at exact dyadic positions. A candidate counts only
when both exact trims admit its points: a recognized complete band, disc,
spherical region or conical band by its exact heights or radius, an arc or
segment by exact orientation and parameter tests, and any other face by piece
5's `face_contains` on a private model copy. The least admitted candidate over
all strata is the minimum. Entities sharing an edge or vertex answer exactly
zero. When the faces' own candidate attains the carriers' lower bound, the
least core distance less both offsets, no other stratum is examined;
otherwise a pair of strata is skipped when its boxes are at least as far
apart as the best candidate. A pair of strata without a closed form, for
example a cone against a cylinder on a skew axis or two circles on
nonparallel planes, that cannot be skipped refuses
`measure.distance-uncovered`. Faces of one checked body never cross inside, so
transversal crossings of a cone with another carrier are not enumerated.
Parallel planar faces keep `PreparedFace::parallel_face_to_face` at the
requested absolute width; a missing witness refuses
`measure.distance-uncovered`.

Centre distance joins the entities' centres: the axis of a cylinder or cone,
the centre of a sphere, torus or circle, a straight edge's carrier and a planar
face's supporting plane. A line or plane that meets a plane refuses
`measure.centre-domain`. The angle is unoriented and acute between the axes of
cylinders, cones and straight edges and the normals of planes, circles and
tori; an axis against a normal takes the complement. Squared cosines 0, 1/4,
1/2, 3/4 and 1 answer 90, 60, 45, 30 and 0 exactly; other angles are outward
enclosures of the principal arctangent. A sphere has no direction and refuses
`measure.angle-domain`. Distances that reduce to rationals stay exact; others
are outward enclosures at up to 256 bits with the ordinary accuracy mark when
wider than requested.

Bounds have inclusive rational limits and no display chord padding. An empty
body has no box. Bounds select vertices, exact axis extrema of conic edges and
interior points whose surface normal is parallel to an axis. Compact carriers
with trims use piece 5's exact `face_contains` classifier on a private model copy;
the query does not change the caller's geometry or topology. That classifier
accepts exact `Point3` as well as the existing rational points. Measurement's
dependency on the Boolean crate is acyclic.

General intersection-branch extrema use endpoint ranges padded by a certified
second-derivative interpolation error. Only panels that can improve an unmet
extremum refine. Each request shares one deterministic arithmetic allowance,
including body requests over multiple faces. If this fallback exhausts it,
`measure.budget-exhausted` refuses the query rather than returning an unfinished
refinement. An unsettled exact candidate predicate returns
`measure.bounds-not-separated`; an unbounded face returns
`measure.unbounded-face`. Numeric extrema enclosures that miss the requested
width carry the ordinary accuracy marks. No query measures display triangles.

## The weight of any closed solid

`catallax_measure::weigh` gives volume, area, centre of mass, inertia and each face's area and middle, each as a `Measured { value, error }` in binary64. `weigh_body` takes a solid of a `Model`, `weigh_numerical` a fitted one, and `catallax_import::tolerant::edit::weigh_opened` or `EditSolid::weigh` an opened or edited one.

- **The interface.** `weigh` itself takes a `Boundary`: faces and edges, with a `Carrier` for each surface and a `Path` for each curve. A carrier says how its parameters run, and gives a point with its derivatives and the nearest place to a point. A path gives a point with its derivative. A new kind of body needs these and nothing else.
- **The method.** Each property is a sum of integrals round the faces, by the divergence theorem and Green's theorem. An edge is followed in the parameters of its face by its nearest points. No triangle and no fitted curve comes into it.
- **The error** is the difference of two quadrature rules, plus the tolerance of a face or its edges over the area of the face. It is an estimate with room, not a proof. For a proof of an exact solid call `mass_properties`.
- **Work.** About one unit for eight points of a surface.

| Code | When |
| --- | --- |
| `measure.not-solid` | the body is no closed solid |
| `measure.open-boundary` | an edge has no face on one side, a boundary runs the wrong way round its face, or the outward areas do not sum to nothing |
| `measure.no-volume` | the volume is not above zero by more than its error, as for a solid inside out; or an error is larger than the solid's box allows |
| `measure.edge-lost`, `measure.edge-range`, `measure.edge-off-face` | an edge could not be followed, runs against its curve, or has a point with no place on its face |
| `measure.unsupported-surface` | a face or edge of a kind with no form in ordinary numbers |

[What was measured](../evidence/one-weight.md)

## What defines correct behaviour

The test writer builds tests from the cases below. Every expected value is a closed form, so tests check that the enclosure contains it, using their own independent high-precision evaluation of the closed form (an interval or ball library used only as a dev-dependency, or a table from a separate program). A test of containment against a transcendental value encloses that value first and checks that the enclosures overlap and that the closed form's enclosure, narrowed until it is much narrower than the result, lies inside it.

Bodies come from piece 3's builders, or are built by hand with piece 3's `add_*` functions as described, with every coedge sense following piece 3's orientation rule and the incidence facts recorded. Results of piece 5 are listed for the cross-check once piece 5 exists; they are not needed to test this piece.

### Primitives

1. `block([a, b, c], identity)` for `(a, b, c) = (2, 3, 5)` and `(1/3, 7, 10^-3)`: volume `abc`, area `2 (ab + bc + ca)` and centroid `(a/2, b/2, c/2)`, all exact (`lo == hi`).
2. `cylinder(2, 5, identity)`: volume `20 pi`, area `28 pi`, centroid `(0, 0, 5/2)`.
3. `sphere(5, identity)`: volume `500 pi / 3`, area `100 pi`, centroid `0`. Its face has no loops, and its poles and seam are inside the face.
4. `cone(2, 1, 2, identity)`: volume `14 pi / 3`, area `(5 + 3 sqrt(5)) pi`, centroid `(0, 0, 11/14)`. `cone(3, 0, 4, identity)`: volume `12 pi`, area `24 pi`, centroid `(0, 0, 1)`; the apex is a vertex loop. In general, for base radius `R`, top radius `r` and height `h`: volume `pi h (R^2 + R r + r^2) / 3`, area `pi (R^2 + r^2) + pi (R + r) sqrt((R - r)^2 + h^2)`, centroid height `h (R^2 + 2 R r + 3 r^2) / (4 (R^2 + R r + r^2))`.
5. `torus(3, 1, identity)`: volume `6 pi^2`, area `12 pi^2`, centroid `0`. Both of its seams are inside its one loopless face.
6. `empty(model)`: volume and area exactly 0, centroid `None`.

### Bodies built by hand

7. The block with a through hole of piece 3's case 20 (`[0, 4]^3` minus the cylinder of radius 1 about `x = 2, y = 2`): volume `64 - 4 pi`, area `96 + 6 pi`, centroid `(2, 2, 2)`.
8. The block with a void of piece 3's case 17 (`[0, 10]^3` with the void `[4, 6]^3`): volume 992, area 624, centroid `(5, 5, 5)`, all exact.
9. The upper half ball of radius `R = 2`: the sphere face (centre `0`, radius 2, axis `(0, 0, 1)`, `ref_dir (1, 0, 0)`, sense `Same`) with one loop, the equator ring edge (circle with centre `0`, normal `(0, 0, 1)`, `radius_sq` 4, `ref_dir (1, 0, 0)`, edge sense `Same`) with coedge `Same`; and the disc face (plane with origin `0`, normal `(0, 0, -1)`, `ref_dir (1, 0, 0)`, sense `Same`) with one loop, the same ring with coedge `Reversed`. Volume `2 pi R^3 / 3 = 16 pi / 3`, area `3 pi R^2 = 12 pi`, centroid `(0, 0, 3R/8) = (0, 0, 3/4)`. The north pole is inside the curved face.
10. A sphere cap: the ball of radius `R = 5` cut by the plane `z = 3`, keeping `z >= 3` (cap height `h = 2`): the sphere face (centre `0`, axis `(0, 0, 1)`) with one loop on the circle with centre `(0, 0, 3)`, normal `(0, 0, 1)`, `radius_sq` 16, and the disc on the plane with origin `(0, 0, 3)`, normal `(0, 0, -1)`. As in case 9, every surface and circle has `ref_dir (1, 0, 0)`, the ring edge has sense `Same`, its coedge is `Same` on the sphere face and `Reversed` on the disc, and both faces have sense `Same`. Volume `pi h^2 (3R - h) / 3 = 52 pi / 3`, area `2 pi R h + pi (2 R h - h^2) = 36 pi`, centroid height `3 (2R - h)^2 / (4 (3R - h)) = 48/13`.
11. The octant of the ball of radius `R = 3` (`x, y, z >= 0`): three quarter-disc faces on the planes `x = 0`, `y = 0`, `z = 0` with outward normals `(-1, 0, 0)`, `(0, -1, 0)`, `(0, 0, -1)`; the sphere face; three edges on the coordinate axes from `0` to `(3, 0, 0)`, `(0, 3, 0)`, `(0, 0, 3)`; three quarter-circle edges, each on the circle of `radius_sq` 9 centred at `0` in one coordinate plane; vertices `0`, `(3, 0, 0)`, `(0, 3, 0)`, `(0, 0, 3)`. Volume `pi R^3 / 6 = 9 pi / 2`, area `5 pi R^2 / 4 = 45 pi / 4`, centroid `(3R/8, 3R/8, 3R/8) = (9/8, 9/8, 9/8)`.
12. Along the seam, the half cylinder `y >= 0` of radius `r = 2` and height `h = 3` on the `z` axis: the cylinder face (origin `0`, axis `(0, 0, 1)`, radius 2, `ref_dir (1, 0, 0)`), which runs from the seam line `(2, 0, z)` to the line `(-2, 0, z)`; the rectangle on the plane `y = 0` (normal `(0, -1, 0)`); the half discs on `z = 0` and `z = 3`. Volume `pi r^2 h / 2 = 6 pi`, area `pi r h + 2 r h + pi r^2 = 10 pi + 12`, centroid `(0, 4r / (3 pi), h/2) = (0, 8 / (3 pi), 3/2)`. The half cylinder `y <= 0`, whose face runs from `(-2, 0, z)` to the seam: the same volume and area, centroid `(0, -8 / (3 pi), 3/2)`.
13. The Steinmetz solid of two cylinders of radius `r = 1` with axes `z` and `x` through `0`: four faces (two on each cylinder), four edges on the two ellipses of piece 4's case 21 (each ellipse split at `(0, 1, 0)` and `(0, -1, 0)`), two vertices. Volume `16 r^3 / 3 = 16/3`, area `16 r^2 = 16`, centroid `0`. The edges are ellipse arcs. With `ref_dir (1, 0, 0)` on the `z` cylinder and `(0, 0, -1)` on the `x` cylinder (the frame `xcyl` of piece 5 gives), the face `x > 0` of the first and the face `z < 0` of the second each contain a stretch of their cylinder's seam.
14. `face_area` of each face of cases 1 to 13, against the closed form of that face (for example `pi r^2` for a cylinder cap, `2 pi r h` for its side, `4 pi R^2` for a whole sphere, `pi R^2 / 4` for a quarter disc), and the sum of the face areas against the body's area.

### Planted faults

15. No test plants a fault. A body that fails `Model::check` is a programming error here, and a face whose sense disagrees with its loops passes `check` but bounds no solid, so its measurement is not specified. That the measurement reads the body is checked instead by the hand-built bodies of cases 9 to 13, which no builder makes.

### Accuracy, budgets and scale

16. For the primitives of cases 2 to 5 and the bodies of cases 9 to 13, with `relative` from `10^-6` to `10^-30` and `absolute = 10^-40`: each enclosure contains the closed form, and its width meets rule 2. The enclosures for tighter accuracies need not lie inside those for looser ones.
17. Under `BudgetPolicy { max_precision_bits: 64, max_work: 10_000 }`, with the default accuracy: each property either contains the closed form, carrying `measure.accuracy-not-reached` with the width reached as the bound when it misses the width, or is refused by piece 1, 2 or 4 (for example `trace` when locating a vertex ends `NotExact`). Under `BudgetPolicy { max_precision_bits: 64, max_work: 0 }`: the bodies of rule 4 answer exactly, since rational arithmetic is not counted; every other property is refused with `measure.budget-exhausted` or by piece 1, 2 or 4. Never a false enclosure.
18. Scale (DESIGN.md, R9): cases 1 to 13 with every length multiplied by `10^k` for `k` in `-30..=30`: volumes scale by `10^(3k)`, areas by `10^(2k)`, centroids by `10^k`, and every enclosure contains the scaled closed form. Placement: the same bodies moved by 20 random rational poses (integer quaternion components up to 100, translations up to `10^6`): volume and area unchanged, centroid moved by the pose.
19. Determinism: the same body and accuracy give identical enclosure ends with a fresh `Decider`, on repeat and on eight threads.
20. A `Decider` whose deadline has passed: each measurement of cases 1 to 13 either refuses with `numbers.deadline` or gives its default-budget answer, never another (ARCHITECTURE.md, "The time budget").

### Results of piece 5, for the cross-check

These are the closed forms of piece 5's cases, for the integration tests once piece 5 is built:

| Piece 5 case | Body | Volume | Area | Centroid |
| --- | --- | --- | --- | --- |
| 1 | `A ∪ B` | 15 | 42 | `(3/2, 3/2, 3/2)` |
| 1 | `A ∩ B` | 1 | 6 | `(3/2, 3/2, 3/2)` |
| 1 | `A − B` | 7 | 24 | `(13/14, 13/14, 13/14)` |
| 10 | `A − B` | `1000 - 90 pi` | `600 + 42 pi` | `(5, 5, 5)` |
| 10 | `A ∩ B` | `90 pi` | `78 pi` | `(5, 5, 5)` |
| 14 | `A − B`, four lumps | `1000 - 250 pi` | `600 + 50 pi` | `(5, 5, 5)` |
| 24 | `A ∩ B` | `16/3` | 16 | `0` |
| 30 | `A ∩ B` | `244 pi / 3` | `68 pi` | `0` |
| 41 | `(A − B) − C` | `1000 - 80 pi + 128/3` | | |

21. How the table's values follow. Case 1: the cubes have volume 8 and overlap in a unit cube, so the union is `8 + 8 - 1`; each cube loses three unit squares of its surface to the other, so the union's area is `24 + 24 - 6` and the difference's is `24 - 3 + 3`; the centroids are volume-weighted means of `(1, 1, 1)`, `(2, 2, 2)` and the overlap's `(3/2, 3/2, 3/2)`. Case 10: the hole removes `9 pi * 10` of volume, `2 * 9 pi` of top and bottom, and adds the wall `2 pi * 3 * 10`. Case 14: the four side faces keep their full area 400, the top and bottom keep `2 (100 - 25 pi)`, and the inner wall adds `2 pi * 5 * 10`. Case 30: a cylinder of radius 3 between `z = -4` and `z = 4` with two spherical caps of height 1 on the ball of radius 5, so `72 pi + 2 pi (1^2)(15 - 1) / 3` and `48 pi + 2 * (2 pi * 5 * 1)`. Case 41: the two holes of radius 2 and length 10 overlap in a Steinmetz solid of volume `16 * 2^3 / 3`.

### Volume and running time of the tests

Cases 16, 18 and 19 are the generated families. They must together run at least 3,000 maths-answered enclosures per test run, from fixed seeds. Measurements at `10^-30` are expensive; keep the default test run under about 10 minutes in release mode on one core, and run the tightest accuracies on a few bodies only.

## Values checked for this description

The architect checked these closed forms with `sympy` and 30-digit decimals in an independent program: the cone frustum's volume, area and centroid height (by integrating the cross-section), `14 pi / 3`, `(5 + 3 sqrt(5)) pi = 36.78240746107114537178...` and `11/14` for `cone(2, 1, 2)`, `12 pi`, `24 pi` and 1 for `cone(3, 0, 4)`; the half ball's `3R/8`, the cap's `3 (2R - h)^2 / (4 (3R - h))`, the half cylinder's `4r / (3 pi)`, the octant's `3R/8`, the Steinmetz volume 16/3 (by integrating square cross-sections); `1000 - 90 pi = 717.2566611769186085383620955...`, `600 + 42 pi = 731.9468914507713160154310220...` and `1000 - 80 pi + 128/3 = 791.3392543794832075896551960...`.

## Speed: measured, never gated

Gauss root certification uses integer Horner evaluation after the normalized
first product. It retains the original brackets, bisection and arithmetic
allowance. Taylor products visit only nonzero terms, in the original
rounding and charge order.

Complete rational patches can reuse a face's quadrature contribution
when its carrier, sense, integration frame, property and refinement match.
The current face still passes its domain checks. Reuse replays both the
refinement allowance debit and the operation's cancellation checkpoints
before the contribution is added to the body sum.

Every refinement round first refines every curved face, as it always has.
If that round spends the request's allowance, its charges go back and it
runs again with the narrow faces' last contributions in place of new
panels. A face is narrow when its contribution is within a quarter of its
share of every component's remaining target. From then on every round
reuses them. A request that fits its allowance keeps the same rounds,
answer and work.

Rectangle rounds go up to depth 2. When that round splits, no round has
an enclosure yet and some face is a rational patch, one more rectangle
round runs at depth 2 in which a rational patch panel whose integrand
splits halves both ways, at most four times. Panels that do not split
cost what they did. A round that still splits returns its charges, and the
rounds after it are the ones that followed the split before. A large chart
face whose area integrand is not separated from zero over a whole panel
then still gets a first enclosure.

No test fails for speed. A benchmark target measures and prints:

1. time of each property against requested accuracy (`10^-6` to `10^-30`) for each primitive and the bodies of cases 7 to 13;
2. the `Decider` counters each call adds (`DecisionStats`, including its `max_bits`), the wall time, and the width of every enclosure returned. The precision and `Ball` work of measurement's own integration are not reached through the `Decider`, so no public interface can observe them; the benchmark records them as not observable until an observation interface exists;
3. time for the results of the initial Boolean cases.

The numbers are written to the benchmark output so later runs can be compared.

## Feature recognition

`catallax_app::recognition` reads a body's features off its faces: round holes, groups of equal holes, round bosses and round-ended slots. It builds nothing and changes nothing. `recognise` takes a body in a model, exact or within a tolerance; `OpenedStep::solid` gives the one of an opened STEP file. It works on `catallax_mesh::skin`: points along the edges and the outward normals of the faces there.

The method is the rule-based one of the literature (the attributed adjacency graph of Joshi and Chang, 1988): features are patterns in the faces, the side of each surface that holds material and the way faces meet along edges. OpenCASCADE's open source and SMLib have no feature recogniser to follow.

| Feature | Rule |
|---|---|
| Wall | The faces of one circular cylinder or cone that meet along edges, with material on the same side. A spline surface counts as the cylinder or cone it stands for |
| End of a wall | Its border at the far side along the axis, looked at in 360 places round it. The next face, at that border, leads away from the axis (open) or towards it (closed); the greater part of the turn decides. A face that carries straight on is followed to its other border. Where the face could not be read, the end is neither |
| Hole | A wall with material outside that leaves no gap of half a turn, has an end known to be open, and has nothing standing in it for half of its length or more. Through when both ends are open, blind when one is closed, not known when the other end could not be read. Depth is the distance between two ends that lie square to the axis within a thousandth of the radius |
| One hole | Walls of one size on one axis are one hole where a groove, another hole or a saw cut parts them: the facing ends are open, no face closes the way between, and the cut is less than half as long as the wall on its two sides |
| Tapered hole | A conical hole wall. Beside a steeper wall it is one when it closes by less than 45 degrees in all and is at least half as long as its narrow end is wide; otherwise it is that hole's countersink, step or point. One alone is a hole when it goes through or is deeper than it is wide on each side |
| Hole pattern | Holes of one diameter and depth with parallel axes that come out on the same faces, past their countersinks, rounded rims and counterbores. A hole is in at most one pattern |
| Boss | A closed wall with material inside, one open end (the face it stands on) and one closed end (its top) |
| Slot | Two walls of one radius with material outside and parallel, different axes, joined by two planar faces that are parallel, along the axes and a diameter apart. Blind when a face that meets all four has no edge of its own, not known when a face beside it could not be read |

The half turn is what holds a pin: a wall round more than half of one keeps it from leaving sideways, a slot's end does not. The way out has to be narrower than the pin by a thousandth, so a half hole at the edge of a circuit board is none. Parts of one wall that slots cut from each other are one hole when together they hold the pin, and each gap either widens the hole or leaves half of the wall standing. A hole is blind where a pin of its size stops, also at a ledge or a rounded floor.

Holes are taken only from shells that bound the material from outside. A hollow sealed inside it has no way in. A model and a numerical body state their shells. On a tolerant body they are the faces its edges join, and each lies inside or outside the others by the solid angle it takes up (Van Oosterom and Strackee, 1983). A shell whose faces look the wrong way for where it lies is turned.

This is a reading in binary64, not a proof. Two walls are one, and two axes the same, within a thousandth of the radius; parts of a wall that nothing joins, within a hundredth. A face that cannot be read is named in `unread`. The features of the others stay, one that needs that face is missing, and what only that face could tell is `None`.

Each width of a stepped hole is a hole. The two walls of a tube, or the two ears of a fork, have a hole each. Not read: openings that are not round, and holes whose thread is modelled down to the point where no round wall is left. Pockets, steps, fillets and chamfers are in no feature.

Checked by `recognition*.rs` in `crates/catallax-app/tests`, the unit tests of the module, and against OpenCASCADE and parts drilled at random by [`tools/hole-finder`](../../tools/hole-finder/judge.py). Results are in [the evidence](../evidence/hole-finder.md).

## Out of scope for this piece

- Measuring meshes or sampled geometry, ever.
- Any tolerance. This piece has none.

## Fitted rolling-envelope blends

The engine has no chart for a fitted carrier or for a cylinder trimmed by its
rail, so it keeps `measure.unsupported-surface` for them. `volume`, `area` and
`volume_area_centroid` instead read such a body through `Model::blend_base`, as
the unfilleted base plus the blend's exact ring: one circular section over the
untouched angle and one sector integral per mouth, each from the exact rolling-ball
definition. These results enclose the definition and the fitted carrier.
`blend_definition_properties` leaves out the carrier's displacement. Each sector
integral is enclosed panel by panel, and the volume between an envelope and its
carrier is bounded by the tube argument in `junction.rs`. Area stays the
definition's, because a position bound says nothing about a carrier's area.

`mass_properties` and `inertia` support rolling envelopes and through-ring
rolling saddles. A saddle loop or sphere band returns
`measure.unsupported-surface` before measurement work starts. The detail is
`second moments of a saddle loop are not covered` or
`second moments of a sphere band are not covered`, respectively.

Standalone `inertia` certifies volume and first moments for the parallel-axis
shift. It uses band area bounds for carrier slack and skips surface area
certification.

Both functions combine the base's raw second moments with the ring's.
The integration anchor is the midpoint of the centroid enclosure, formed
using first moments and carrier slack relative to a body-local frame.
The untouched section has closed per-radian second moments, turned through the
untouched angle. Each mouth sector adds the squared height, height times the
distance along `toward`, and the squared distances along `toward` and
`across`, by the same axial divergence fields over the envelope alone. A
through-ring saddle adds six more column integrals over its shadow, whose floor
terms go round the two closed curves with polynomial potentials in `u2`. The
tensor pass integrates volume and moments, then uses the difference between
the saddle's foot and the anchor to express the moments in model axes. Each
carrier tube bounds the difference between the exact and fitted solids.
Its volume bound times the product of the two coordinate reaches from the
anchor bounds the change in each raw second moment. The resulting tensor
encloses the centroidal inertia of both solids. The base receives half the
tensor's refinement allowance, rounded down, and divides it among the six
unique entries. The ring reserves work for the transforms from the remaining
allowance, then splits its share among the saddles and the envelope ring.
Each distinct mouth shape
gets one share of the envelope allowance. A sector normally begins at up
to 64 bits. It uses a funded higher precision if the chart needs it or
panel refinement stalls before reaching the requested width. It keeps
the narrowest certified enclosure for each component and stops as soon
as all four widths are met. Each panel reserves work for two density
evaluations and the four sums. A five-coefficient jet product has 15
multiply-add pairs. At either evaluation, there are at most 151 polynomial
coefficient products, 21 trigonometric terms of degree at most five, and
four integrals using the same cache of those terms. The arctangent and pi
series are charged at their guard precision. Through saddles reuse the
carrier ranges from the centroid calculation.

`face_area`, `face_centroid`, `edge_length` and `edge_midpoint` refuse for a
fitted rail or a face it trims because the rail has no certified arc integral.
These queries refuse before measurement work starts.

The P5 test bounds the axial inertia independently. It integrates the
housing annuli minus the four drilled and countersunk holes, then bounds
the added fillet material. In the half turn whose radial planes miss
every mouth centre by more than 6 mm, the fillet has the ordinary
quarter-circle profile. The test brackets its integral with endpoint
rectangles of width 1/64 mm, using that the profile height falls as the
radius cubed rises. On the other half turn, the added material has
nonnegative inertia and lies between radii 12 and 16 mm and at most
4 mm above the flange. That annular slab bounds the error from leaving
those sectors unintegrated. Fourfold symmetry puts the exact centroid
on the axis, so its height does not enter the reference.

The square saddle test independently integrates the fitted body's closed
mesh by oriented tetrahedra. The straight interpolation from each exact
surface patch to its mesh triangle stays in that triangle's certified chord
neighbourhood. Outside the union of those neighbourhoods, the shell's
winding number cannot change. For a triangle of area A, perimeter P and
chord bound d, its neighbourhood has volume at most
`2 d A + 2 d^2 P + 5 d^3`. Weighting those volumes by the largest
coordinate magnitudes in each neighbourhood bounds the errors in volume,
first moments and raw inertia before the centroid shift.

The same fixture's exact wide rail is supported by the cylinder of radius
10. Multiplying its radial coordinates by 11/10 recovers the unit ball's
centre, so its horizontal distance to the narrow axis must be 5. The test
checks that the fitted rail departs from this condition. The exact band's
projection normal to the narrow axis covers the ellipse bounded by the
wide rail, less the narrow disk. The ellipse has semiaxes 50/11 and 5.
Its area supplies a lower bound on the band area used in the tube allowance.
The exact wide rail also reaches height 10, so its distance above the
centroid supplies a lower bound on the tube's axial reach.

Ring bands read the same way. A rolling saddle's or a sphere band's pocket is one
set of integrals round its ring, added to the base or taken from it by the rail's
neighbouring face. The sphere band, where a cylinder passes through a sphere off
its centre, stands its pocket on the sphere in columns along the cylinder axis:
the band term is the canal-surface integral of the saddle, and the sphere's floor
and area over the pocket's shadow go round the two circles that bound it by
Green's theorem, with algebraic potentials (`saddle/sphere.rs`). The cylinder's
lost strip is an integral of height against angle. Two sphere bands with the
same radii, gap and sides have the same pocket in their own frames, mirrored
when their rings lie on opposite sides of the centre, so the second reuses the
first's integrals and only its moment moves to its own frame. Each band's carrier bound
enters through the same tube argument, so the whole body's volume width states
what the fitted bands add.
