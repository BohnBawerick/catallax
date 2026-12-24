# Steps after an imported part that is not exact

Most public STEP files open with a tolerance and no exact model, and no command worked on them. A recipe now goes on from such a part: cuts, bosses, holes, fillets, chamfers, mirrors and patterns, one after another. The rules are in [RECIPE.md](../RECIPE.md#4183-steps-after-a-part-that-is-not-exact). The files below are other people's work, so none is stored here.

## Root cause and class

- **Root cause.** Every construction asked for an exact model, or for a numerical body that Catallax's own fits have and few imported parts get. An imported part's faces, edges and stored tolerances are all a construction needs.
- **Class.** Every opened solid, whatever its surfaces and however it was opened.
- **Two ways were compared** on 13 files. Numerical admission covered 2 of them, because it needs a proof for each edge and has none for most surface kinds. Constructions that read a solid with its stored tolerances worked on all 13, so that is what was built.
- **Method.** One binary64 solid with a tolerance on each corner and edge, and one Boolean on it. The Boolean follows OpenCASCADE's general fuse: corners, edges and faces within their tolerances become one shared piece first, the shared curves are cut at those corners, each face is cut along what crosses it, and each part is kept by the side it is on ([specification](https://dev.opencascade.org/doc/overview/html/specification__boolean_operations.html)).
- **What it replaces.** The fallback from this path to the numerical bore, and the bore's own construction ([holes](tolerant-holes.md)).

## Rules that hold for every shape

Each of these took the place of a sample count or a nearest-point guess that some part had broken.

| Question | Rule | Source |
| --- | --- | --- |
| Where does an edge go through a face? | A signed distance changes no faster than the path is long, so a stretch is clear when its ends are farther off than its length reaches. What is left is halved until a cubic through its ends also gives its middle. No size of a feature is assumed. | Hart, *Sphere tracing*, 1996 |
| Where do two faces share a curve? | The same bound clears the cells of a grid. A closed curve that no grid line meets goes round a place where the distance turns, so the least distance is followed down. | Sederberg, Christiansen and Katz, 1989 |
| Which boundaries belong to one region, and is a point in a face? | A path across the face stays in one region from one crossing to the next. Nothing is decided by the nearest boundary, which can lie across a tube. | the Jordan curve theorem; a torus is crossed both ways |
| What is the nearest point of a spline face? | The face is held in boxes of its Bézier control points, and the search ends when no box is nearer than the best point. | Ramshaw, *Blossoming*, 1987 |
| What if two walls touch? | Surfaces that go no deeper than 0.000001 mm into each other share no curve. The result names the place. | |
| What if a body touches itself along an edge or at a corner? | Each wedge of material gets its own copy. | Hoffmann, *Geometric and Solid Modeling*, 1989, chapter 2 |
| What if a spline face closes on itself and the file has no seam? | Its border goes where no edge crosses it. If every place has an edge across it, those edges are cut there. | OpenCASCADE's shape healing cuts at the seam too |
| What if the bodies of a file run into each other? | A tool joins the bodies it meets itself, whatever their order. The others stay as they are. | |

## Checked along lines

For two solids and any line, the parts of the line inside a union, a difference or an intersection follow from the parts inside each solid. No other kernel, mesh or volume is needed. [`tolerant_parts.rs`](../../crates/catallax-features/tests/tolerant_parts.rs) checks this on 26 kinds of contact, from a corner on a corner to a ring round a bore, and on 31 random placements.

A wider scan put a block, cylinder, cone, ball and ring together at 4,960 random places and angles: 14,880 Booleans of 100 lines each. None was wrong. Two placements, six Booleans, were refused, both where a ring almost touches the other wall. An early run of this scan had 289 wrong or refused, and the rules above came from those.

## The 422 public files

Each file took two cuts, a slot through the whole part, a boss, a mirrored copy, a row of three, and up to five fillets and five chamfers, at the default allowance of 20 million. Only fillets and chamfers that OpenCASCADE completes were tried. 386 files open with a tolerance, and 36 open exact and take the exact steps as before.

| Step | Tried | Built | Refused | Files that take it |
| --- | ---: | ---: | ---: | ---: |
| Cut a pocket | 832 | 828 | 4 | 420 |
| Cut a slot through the part | 422 | 413 | 9 | 413 |
| Add a boss | 422 | 417 | 5 | 417 |
| Mirror | 422 | 416 | 6 | 416 |
| Row of three | 422 | 409 | 13 | 409 |
| Fillet | 1,092 | 766 | 326 | 306 |
| Chamfer | 1,014 | 649 | 365 | 266 |

**420 of the 422 files take a cut.** The other two run out of work: nir-071 opens exact and its exact cut costs too much, and reading tur-001 for a step costs more than the allowance.

Results on tolerant parts were read by OpenCASCADE 8.0.1.1 and compared with its own result for the same step. All are valid there, and all but 39 have a volume within 1 part in 10,000. The 39 were looked at one by one:

- **27 fillets and chamfers** run along less of the outline than OpenCASCADE's. In each, the outline turns by 0.6 to 4.9 degrees at a corner. OpenCASCADE carries on over it, and this stops there.
- **7 cuts and slots on threads** (nir-029, tur-004, tur-005 and tur-006) differ because OpenCASCADE's result is wrong. It gets up to 480 of 1,500 points on the wrong side. This result had at most 3 such points. Four of them were tried again with 41 rays each, and the rays gave the same answer for the source and for this result.
- **4 mirrored threads** (tur-004, tur-005, tur-006 and tur-009). OpenCASCADE's integral gives different volumes for a thread and its mirror image. On tur-005, the one measured along lines as well, both copies are equal.
- **One boss** (nir-053). OpenCASCADE adds a seam that runs along an edge of the part, and reads faces that do not close. The mirror image of the same part, nir-052, reads well.

Volumes are taken body by body. OpenCASCADE measures a shape about one centre, and a boundary with a gap measures more the farther that centre is, which first made the two loose blocks look 1.1 parts in 10,000 off.

The files come from 13 projects. In 11 of them at least two files take all seven steps. The other two have one file each:

- **lou-001**, 34 bodies that run into each other, takes everything except the row of three, which runs out of work.
- **az9-001** takes the cuts, the boss, the mirror and the row. Its fillets and chamfers are refused: the strip runs off a face, passes through another part of the body, does not fit, runs past a neighbouring edge, or could not be followed closely enough.

The two blocks with a loose corner take every step and agree.

## Work

A result is written as STEP and read from those bytes. The reader used to place each edge on its curve again and measure 17 points of it, which cost 17 to 25 million on parts of 200 to 600 faces. In that run 138 cuts and slots ran out of work. The writer now hands the reader the ranges, points and u/v values it has just written, and 12 cuts and slots run out. The median step takes 0.5 million units and 0.07 s, and nine in ten take under 4.1 million and 2.6 s.

## What is left

- **Fillets and chamfers.** OpenCASCADE builds a valid body for 247 of the 326 refused fillets and 271 of the 365 refused chamfers, so most of these refusals are limits of this construction and not of the shape. 73 of the chamfers are on exact parts, where picking the edge nearest a point is not supported. In 212 refusals the strip does not end cleanly: it does not reach the face at its end, misses the edge beside it, or meets the next strip at an angle. The outline has a corner of 0.5 to 6 degrees in 108 of these. In 62 more the face at the end leans less than 10 degrees from the edge. The other 42 are not traced.
- **Work.** Rows and mirrors of the largest parts run out.
- **Near tangency.** Two faces that almost touch along a long stretch may be refused, as in the two placements of the scan.
- **The display of a closed spline face.** After a step, a face whose edges start on its border can be drawn too coarsely. The fine display pass reaches its refinement limit there and a coarse one takes over. A rod with such a wall is drawn with 2.5% too little volume. The solid is right, and so is the file.
- **The gap from a spline or turned face is measured and not proved.** It is read at four points in every smooth piece of an edge. From the other surfaces it is a [bound over the whole edge](tolerant-holes.md#method).

## Next steps

- **Mitred strips.** Neighbouring strips should end on each other at a small corner. That covers the 27 shorter runs and the 108 refusals at small corners.
- **`boolean_tolerant` can go.** It cuts Catallax's own fitted bodies and is about 9,300 lines with its fillets. It refuses intersections, numerical tools and unions with a tool of several lumps, and this Boolean takes all three. Two things have to move first. Its results carry a gap proved over each whole edge, so [`edge_proof`](../../crates/catallax-topology/src/numerical/edge_proof.rs) has to read an `EditSolid`. And bend, twist and the numerical STEP writer read a `NumericalBody`, which this one does not make. `catallax-boolean/src/numerical.rs` would go with it.
- **One binary64 geometry.** The [reader that opens every body](open-every-body.md) and this one each evaluate curves and surfaces and find nearest points, by the same method. `edit::geom` should read the reader's carriers. Its gap measure climbs to the widest place, and should replace the four points a piece used here.
- **Union of touching copies** already works.
- **Split** is this Boolean with a half space, keeping either side.
- **Shell** and **draft** need each face moved and its edges found again where the moved faces meet. `section::sections` finds those curves. What is missing is an offset of a spline face, and the rule for a face that shrinks away.
