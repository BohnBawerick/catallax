# Surface and wire bodies

Milestone 2.3 adds library-level surface edits, free spline wires and constructed-face sewing. These are geometry APIs, not new recipe operators or SolidDraft commands. Numerical bodies remain separate from exact models.

## Body roots and STEP

`BodyKind::Surface` contains face shells without asserting material. `BodyKind::Wire` contains nonempty ordered `Wire::coedges` paths and no lumps. Solid and surface bodies have empty `Body::wires`; empty bodies have neither wires nor lumps. Every existing body constructor supplies the new field.

Wire paths may be open or closed. Consecutive directed endpoints must share a vertex; a ring edge is a complete one-edge path. Coedges and edges cannot be repeated within the body's wire paths. Crossings do not imply a material or face-regularity claim. Body traversal, counts, journal replay and isometries preserve wires. Reflection preserves a wire's directed traversal rather than applying the outward-face loop reversal rule.

The `CXBODY` envelope writes version 7 for certified and numerical handovers. Version 2 added wire lists, version 3 added entity tolerances, version 4 added native rays and shared-sphere ellipse provenance, version 5 added the parameter tubes of traced intersection curves, version 6 lets a spline chart name the source its controls are written out from, and version 7 writes equal definitions once, short counts and references, and no table that follows from the fields beside it. Readers accept supported layouts from versions 1 through 7. They supply empty wire lists before version 2, omit entity tolerances before version 3, and omit shared-sphere provenance before version 4. Existing solid, surface and empty discriminants retain their values. Earlier numerical records with obsolete positional native trims still refuse through their existing per-record tags.

STEP preserves the actual kind:

- Surface bodies use `SHELL_BASED_SURFACE_MODEL`; actual boundary uses decide whether each shell is open or closed.
- Wire bodies use `EDGE_BASED_WIREFRAME_MODEL` with one `CONNECTED_EDGE_SET` per path.
- Solids retain their closed material representation. Mixed exports use the generic shape representation.

Numerical export writes a surface body with its own kind and records its tolerance; it does not admit the written values again. Its audit admits them with the same kind instead of forcing an open sheet through solid admission.

## Public operations

| Operation | API | Contract |
|---|---|---|
| Free spline wire | `catallax_topology::spline_wire` | Exact active-domain clamping and rational endpoint joins; no snapping or input mutation. Returns a fresh model and wire body. |
| Finite spline sheet | `numerical::surface::SplineSurfaceBody::new` | Retains the rational generating patch and builds a separate numerically admitted surface body. |
| Trim | `SplineSurfaceBody::trim` | Exact rational extraction of a nonempty parameter rectangle inside the current domain; rebuilds boundary topology and retains history. This is parameter trimming, not surface/surface intersection trimming. |
| Extend | `SplineSurfaceBody::extend` | Extends one chart side to an external parameter value with a ruled strip, built in exact rational arithmetic. The old knots and controls stay, so the extended sheet equals the old patch exactly on its domain, and the strip joins it C1. When the exact strip or its sheet refuses, for example on a weight that is not positive, the earlier binary64 candidate is used, and an independent 9-by-9 sample grid checks the old patch within the caller's tolerance (`surface.extension-retained-source-samples`). |
| Certified spline offset | `SplineSurfaceBody::certified_offset` | [Fits and certifies a single spline sheet](#certified-spline-offset). |
| Move a skin | `numerical::surface::skin::move_skin` | [Moves all faces of a tangent skin](#moving-a-whole-skin) by one distance and keeps their shared edges, or names the place that stops it and the largest distance that works. |
| Thicken | `SplineSurfaceBody::thicken` | Retains the original rational cap unchanged. The signed unit-normal offset uses cubic interpolation with simple knots on every source-span subdivision and Greville nodes. Independent 7-by-7 checks per subdivision include both one-sided source-knot limits. Two caps and exact common-basis ruled rims share their vertices and edges explicitly. Both signs retain the source-face key and history. |
| Sew constructed faces | `catallax_import::numerical::sew_constructed_surfaces` | Takes native analytic face definitions, not STEP bytes. Reuses the import sewer, source checks and finite-parameter mapper; returns a separately checked numerical solid and the complete sewing/source-pair evidence. |
| Ruled patch | `RationalSplineSurface::ruled` | Exact Euclidean-linear ruling between continuous clamped rational profiles with the same active domain. A common homogeneous product basis retains continuity multiplicities rather than introducing redundant C0 joins. |

Solid thickening and the sampled extension fallback check position error only at their sample points. Whole-domain approximation, global injectivity and absence of self-intersection require separate proofs. Numerical STEP stays marked numerical.

Thickening does not relax the existing strong-monotone bounded-chart admission. A geometrically valid ruled rim can still refuse if that chart certificate is unavailable. The localized regression keeps a 66.7 nm bump within parameter support `[0.270, 0.274]` and checks both caps at 1 nm tolerance on a 1000 mm panel with 0.1 mm thickness. This aspect ratio admits the rims; it does not claim coverage of thinner rims outside that chart certificate.

Sewing uses the existing finite line-segment and identical finite circle/ellipse correspondence rules. Its displacement cap and the numerical reconstruction tolerance are independent explicit controls. Open, ambiguous or disconnected candidates never gain solid authority. The borrowed faces remain unchanged on failure. The report's constructed-definition fingerprint is a diagnostic identity for versioned in-memory text, not an imported STEP digest or a persistence codec.

### Certified spline offset

Pass a nonzero signed distance in millimetres and a mutable `Decider` to `SplineSurfaceBody::certified_offset`. A positive distance follows the unit normal oriented by the cross product of the increasing u and v tangents. The method uses the sheet's tolerance.

`CertifiedSplineOffset::net()` returns the fitted unit-weight bicubic spline. `error_upper_mm()` returns a rational upper bound no greater than the sheet's tolerance. It covers the Euclidean position error at matching parameters over every closed knot rectangle, including one-sided values at source knots. Regularity and fold exclusion come from the [fold test](#fold-test); solid admission needs its own proof.

The general path interpolates signed normal-offset samples using the [prepared bicubic grid](NURBS-TOOLKIT.md#public-api). Its span proof uses exact Bernstein bounds for the squared-length residual, tangential displacement and offset side. It bounds the positive denominator from the unreduced source weights, elevating the Bernstein weights only along axes where they vary. For a higher-degree source with equal weights and a proved affine parameterization, the method builds the translated bicubic Bézier controls directly and bounds the error from the constant normal displacement.

The proof can subdivide a rectangle to tighten the bound without refitting the spline. If the fit and proof cannot meet the tolerance within their refinement caps, the method returns `surface-body.offset-not-certified`. A zero distance returns `surface-body.construction`. Arithmetic and work limits can also refuse the fit.

#### Fitting a spline without a sheet

The free `numerical::surface::certified_offset` takes the source spline and target tolerance directly. Its bound covers the net with its controls rounded to 15 significant digits. With an active work allowance and an eligible spline layout, it can refund a failed global fit and try bounded local refinement. `certified_global_offset` runs the global fit alone and reports adaptive eligibility. After an eligible refusal, call `certified_adaptive_offset` with the same inputs to run only local refinement. The sheet method continues to use the global fit and exact net controls.

When the fitter finds an exact zero normal, it can return `surface-body.offset-zero-normal`. The global-only entry point clears adaptive eligibility for that refusal.

#### Fold test

A certified offset bounds positions only. `numerical::surface::certify_offset_regularity` proves that the offset by every distance between 0 and the given signed distance is regular, so it neither folds nor cusps. It takes the same spline and distance. The test checks every closed knot rectangle, including one-sided values at the knots. A rectangle it cannot prove refuses with `surface-body.offset-may-fold`; there the offset may fold, or the normal may vanish.

With the first and second fundamental forms `I` and `II`, the offset is regular exactly when `I - d II` is positive definite: each principal factor `1 - d k` is then positive, and positive definite matrices form a convex cone, so every distance between 0 and `d` is covered. On a cell of a rational span `X / w`, with tangents `T_a = X_a w - X w_a` and normal `n = T_u x T_v`, the test multiplies the condition by `w^4 |n|`. It then proves `|n| [T_a . T_b] - d w^2 [(w X_ab - w_ab X) . n]` positive definite from exact Bernstein bounds on its diagonal entry and determinant. The length `|n|` lies between two rational bounds, and the matrix is affine in it, so the test proves the matrix at both bounds. A cell that does not close splits, up to 63 splits per knot span.

`OffsetRegularity::fold_radius_mm` encloses the fold radius, the smallest radius of curvature towards the offset side. The proof places it strictly above `|d|`. Its upper end is the radius at the knot-span centre that curves most towards that side. The test is local: two distant parts of a face can still offset onto each other. Numerical admission does not check that either, so a caller that builds a solid from an offset proves the separation itself.

### Moving a whole skin

`numerical::surface::skin::move_skin` moves every face of a `Skin` by one signed distance along its outward normal: positive outwards, negative into the material. It returns a `Skin` with the same vertices, edges, loops and faces. The input is plain binary64: spline surfaces, rational or not, with loops of shared 3D edges. The faces may be trimmed, closed on themselves, or have a side that is one point. The skin may be closed or open. Nothing in the input says where a face came from.

**One condition.** The skin can move by every distance up to `d`, without a fold and without two parts meeting, exactly when no ball of radius `d` that touches it from that side at a point `p` holds another point `q` of it:

`|q - p|^2 - 2 d (q - p).m(p) > 0`, with `m` the unit normal to that side.

The largest such `d` is the reach to that side (Federer, "Curvature measures", 1959, section 4). It ends at the tightest radius of curvature or at two points that face each other (Aamari and others, "Estimating the reach of a manifold", 2019). So the fold test and the test for parts that meet are one test.

**Proof.** The skin is cut into cells that hold their points and normals as polynomials of order two with a bound on the rest, from Bernstein coefficients (Taylor models: Makino and Berz, 2003). A cell is measured from its own middle and in the frame there, so the bounds do not depend on where the skin lies or how it is turned.

- For two cells the condition is put together from those polynomials first and bounded after, so what cancels does so. It is a quadratic in the four parameters. Its bound is its tangent plane near the least point, less what Gershgorin's theorem leaves open of the square form.
- Cells that touch cannot be decided that way, because both terms go to zero. Take the part of the skin that goes on from a cell over a rectangle square to the cell's normal. If its normals stay near that normal, and its curvature `k` to the side keeps `d k` below the cosine of the angle between them, and no border of the skin lies over the rectangle, it is one graph over all of it. A plane section of it has curvature below `1/d` (Meusnier) and cannot come back into a circle of radius `d` that touches it (Blaschke's rolling theorem in the plane).
- By a border there is no such sheet. Two cells of one face are then compared along the straight way between them in the surface's parameters. The points are the integral of the derivative apart, and leave the first tangent plane by the integral of the second derivative. So the condition is a quadratic form in that way, bounded from below by the ranges of both derivatives. For two faces with a common edge the way goes through the place on the edge where it does not turn, and the bounds of both faces add up.
- A side that is one point has a curvature bound too. With `h` the way from that point the surface there is `at + h R`, and `h` divides out of both forms where the directions `R` at the point lie in one plane.
- A cell that is not decided is halved along the parameter that costs the bound most, or along which the two derivatives of the surface change most. A cell waits for a neighbour that has to be halved first.

**Answers.** `SkinRefusal::TooFar` holds a `WallLimit`: what stops the skin, the faces and points there, and `largest_mm`. That distance is not an estimate: the same proof was run at it. It is a twentieth to a fifth below the true limit. It is `None` where the work ran out before a distance was proved, or where the place lets no wall through that is worth one; the place is still named. `SkinRefusal::Crease` names an edge, or a line inside a face, where the skin is not tangent. Both turn into a `Refusal` with the codes `surface-body.skin-too-far` and `surface-body.skin-crease`.

**Parts that may meet.** With `SkinOptions::may_meet` only folds are ruled out: every cell of the skin is proved to be curved less tightly to the side than the distance. Two parts of the moved skin may then run into each other, and the caller cuts them.

**Moved faces and edges.** A moved face is a bicubic spline through the true moved points at Greville nodes. A normal keeps one derivative fewer than its surface, so the knot multiplicities follow the source's; `certified_offset` uses simple knots and suits a face that is smooth throughout. With `V` the way from a point to its image, `|V|^2 - d^2` and `V x n` are polynomials that bound the error over the whole face (`MovedSkin::error_mm`, at most `SkinOptions::fit_mm` but for the lines below). An edge is one curve in the source edge's parameter, fitted to the mean of its moved faces, with its largest gap to them as its tolerance.

**Limits.**

- The proof is in binary64 with a margin for rounding, not in exact arithmetic.
- The condition is proved for the true moved skin. The fitted faces are within `fit_mm` of it.
- Edge gaps are read at stations and stored with a tenth on top.
- The condition may be missed by a hundredth of `fit_mm`, and between two faces that share an edge by what they miss each other there. A gap at an edge may be `join_mm` and the edge's own tolerance, but no more than half the distance beyond `join_mm`.
- Faces that meet at a small angle part by the distance times that angle. More than `SkinOptions::join_mm` is a crease. The same holds for a line inside a face, and for the line where a surface closes. A smaller angle inside a face adds up to one and a half times its parting to `error_mm` beside the line.
- Folds smaller than `fit_mm`, which a pole of an imported face can have, are not excluded. Nor are folds nearer to a pole than a millionth of the distance.
- A side of a surface whose controls are within 1e-7 mm of one point is taken as that point.
- Two free borders that lie on each other within `join_mm` along a length are taken as a common edge: tangent, the skin goes on there and stays slit; at an angle, they are a crease. The gap has to run across the borders, and the faces have to leave them on opposite sides. Borders that only touch at a point or end to end are not joined.
- The condition is asked of the skin alone. A caller that hollows a body checks the moved skin against the faces it left out.

## Algorithm choices

The donor pin remains SMLib `c9c5979f04cea8c38213004d4f04df0dcfb40d05`; existing port attribution stays in [THIRD-PARTY.md](THIRD-PARTY.md).

| Operation | Compared approaches | Choice |
|---|---|---|
| Wire topology | [SMLib wire shells and edge uses](https://github.com/NVIDIA-Omniverse/usd-brep/blob/c9c5979f04cea8c38213004d4f04df0dcfb40d05/.agents/skills/smlib-brep-model/references/brep-format.md); [OCCT MakeWire](https://occt3d.com/dev/doc/refman/html/class_b_rep_builder_a_p_i___make_wire.html) | Separate free directed uses, with exact ordered endpoint joins. No tolerance welding or partial-result publication. |
| Rectangular trim | SMLib homogeneous knot splitting; [OCCT rectangular trimmed surface](https://occt3d.com/dev/doc/refman/html/class_geom___rectangular_trimmed_surface.html) | Existing exact tensor extraction, not a fitted replacement or an intersection solver. |
| Extension | SMLib `N_SrfExtendByParamDist`, `NL_G1R`, in [NL_SrfAdv.cpp](https://github.com/NVIDIA-Omniverse/usd-brep/blob/c9c5979f04cea8c38213004d4f04df0dcfb40d05/source/SMLib/src/NL_SrfAdv.cpp); [OCCT ExtendSurfByLength](https://occt3d.com/dev/doc/refman/html/class_geom_lib.html); solidcore's homogeneous tangent extension, as an idea | SMLib's G1 ruled strip of one span, with each row's last control leg continued in homogeneous coordinates rather than in Euclidean space. The strip then joins the old patch C1, so SMLib's removal of one copy of the old end knot always succeeds, exactly, and no sample check is needed. With equal weights on each end leg the strip is SMLib's. When a new weight of the exact strip is not positive, the existing `catallax-trace::surface_extend` candidate with its parameter remapping and retained-source samples is used instead. No donor, solidcore or OCCT code is copied. |
| Normal offset for thickening | SMLib `SmOffsetSurface` unit-normal law and tensor interpolation; [OCCT OffsetSurface](https://occt3d.com/dev/doc/refman/html/class_geom___offset_surface.html) and [BSplSLib prescribed-knot interpolation](https://occt3d.com/dev/doc/refman/html/class_b_spl_s_lib.html) | Keep the original cap. Evaluate the signed normal law and use OCCT's prescribed-knot approach with the existing exact rational tensor solver. Source-span knots prevent a narrow source feature from falling between global nodes; simple cubic knots retain C2 joins. Independent per-span checks remain sampled. |
| Moving a skin | SMLib `SmOffsetSurface` and [OCCT BRepOffset](https://occt3d.com/dev/doc/refman/html/class_b_rep_offset___make_offset.html), which move each face and then intersect or extend neighbours; Maekawa, "An overview of offset curves and surfaces", 1999 | Prove the reach of the whole skin first, then move the faces on their own parameters. Tangent neighbours keep their edge, so nothing is intersected. |
| Ruled rims | SMLib `N_CreateRuledSrf` blends in [NL_SrfAdv.cpp](https://github.com/NVIDIA-Omniverse/usd-brep/blob/c9c5979f04cea8c38213004d4f04df0dcfb40d05/source/SMLib/src/NL_SrfAdv.cpp); [OCCT two-curve BSpline filling](https://occt3d.com/dev/doc/refman/html/class_geom_fill___b_spline_curves.html) | Use a common spline basis, not a four-boundary Coons sum. Exact homogeneous products give Euclidean-linear rulings even when profile weights differ. Knot multiplicities retain input continuity so STEP decimal rounding does not depend on redundant C0-join constraints. No numerical admission rule changes. |
| Constructed-face sewing | SMLib stitch-then-solid validation; [OCCT Sewing](https://occt3d.com/dev/doc/refman/html/class_b_rep_builder_a_p_i___sewing.html) | The existing import lane's mutually unique boundary matcher and subsequent checks. Its private algorithms and byte-import entry paths are unchanged. |

## Reproduction and observed proof

Run on a build host, with scratch directories outside the checkout:

```sh
cargo test -p catallax-topology --test wires --test surface_thickening
cargo test -p catallax-app --test handover version_one_bodies_keep_geometry_history_and_empty_kind
cargo run -p catallax-step --example surface_bodies -- /tmp/cx-surface-bodies
cargo run -p catallax-step --example surface_bodies -- /tmp/cx-back-thicken -2/5
cargo run -p catallax-step --example wire_bodies -- /tmp/cx-wire-bodies
cargo run -p catallax-import --example constructed_sew -- /tmp/cx-constructed-sew
```

| Scenario | Construction and export work units | Observed result |
|---|---:|---|
| Curved sheet, exact trim, tangent extension, positive thickening | 2,524,356 | Three surface STEP files and a six-face solid; positive volume 12.808125482551871 mm³. |
| Same chain with negative thickening | 2,523,784 | Correctly oriented six-face solid; positive volume 12.792125695277552 mm³. |
| Open, multi-edge closed and single-edge closed spline wires | 9,455 | Three STEP wireframes, correct unique edge/vertex counts, no faces or solids. |
| Six independently constructed planar faces | 408,897 | Twelve recorded seam matches, a six-face solid of volume 24 mm³, and refusal of the open five-face sibling. |

The wire regression also verifies actual directed geometry after replay onto a grown model and reflection. Artifact imports used `cadquery-ocp==8.0.1.1.0`, direct `StepToTopoDS_Builder` surface/solid/wireframe entry points, `read.stdsameparameter.mode=0`, and `read.maxprecision.mode=0`. All written artifacts passed `BRepCheck_Analyzer` without `TransferRoots`, `ShapeFix` or an explicit healing pass. These checks do not establish global self-intersection absence.

Focused regressions also check non-clamped wire geometry, both localized caps at 1 nm tolerance, exact ruled interpolation between unequal rational bases, prescribed-knot endpoint admission, and authentic pre-wire handovers. Each signed thickening chain stays under the 20M work target. It exceeded that target while extension used a binary64 candidate and a sampled check.
