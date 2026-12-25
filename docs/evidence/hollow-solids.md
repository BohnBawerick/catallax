# Hollow solids and caps at a pole

Measured on 25 December 2026 on Linux x86, release builds, against main at `1e8bacf0c`.

## Hollow solids

**Root cause.** A fitted body was one connected shell. A solid with a hollow has two, so every path that needs a fitted body or a flat list of its faces refused it: the definition the feature finder reads, direct face edits, fitted admission at opening, and the fitted STEP writer.

**Method.** A shell is what its shared edges join. A solid is any number of shells, as ISO 10303-42 has it in `brep_with_voids`. A fitted build with more than one shell now decides two things before it measures anything (`crates/catallax-topology/src/numerical/shells.rs`).

- The shells keep clear of each other by more than the body's tolerance. Every face is covered by patches that lie in the convex hull of a few points: the control points of the patch, by blossoming for a spline and by the rational quadratic form of an arc for a round (Piegl and Tiller, "The NURBS Book", sections 4.4 and 7.3; Ramshaw 1989). Two patches with a plane between them are apart. What is not apart is halved.
- Each shell lies where its side says, an outer shell in the open and a hollow in material. Once no shell crosses another one point decides, by the signed crossings of a ray. A ray that grazes a face or runs near an edge is not counted, and two rays must agree.

A body with one shell takes neither step, and its work is unchanged.

**What it replaces.** The refusals `retained inner shells require material nesting admission` and `import.checked-body-shells`, the one-shell rules of the direct editor, the sewer, the fitted STEP writer and the tolerant Boolean, and the rule that a declared shell whose faces fall in several groups is no solid.

**Proof.** 1,972 boxes with one hollow block or bar in a random pose, near, through or outside a wall, were checked against the hollow's own corners and rims. Every one inside, down to 0.02 mm from a wall, was taken as a hollow, and none that leaves the box was.

`crates/catallax-import/tests/hollow_solids.rs` moves walls of blocks and bars and of the hollows in them, straight and turned to no particular angle, and reads the volume back from the saved file. A wall that would reach a hollow is refused, and so is one hollow moved into another.

| Case | Before | Now |
| --- | --- | --- |
| Hollow block, bar and mixed solids, 4 poses: flat faces moved and saved | refused | right volume where the pose is exact |
| Hollow written among the faces of one closed shell | opens as loose surfaces | opens as a solid with a hollow |
| `tur-004`, `tur-009` body 0: definition for the feature finder | refused | 54 faces and a hollow of 3 |

## Caps at a pole

**Root cause.** Main already opens these caps, in about 0.01 s: its first pass follows an edge in binary64 and spends no proof on it. Two faults were left in drawing them.

- `preview_step` drew an edge through the points its own curve needs. A chart draws a pole as a line, and an edge beside a pole runs along that line between two of its points. The chord then cut across the face, and no point inside the face could mend it. The boundary is now halved where a chord bends off its edge on the chart, as the other way of drawing already did.
- A surface swept from a trimmed circle was compiled from the whole circle. A ball swept from half a circle then has every point twice, and beside a pole the boundary jumped from one to the other. A sweep now ends where its profile's trim does.

A nearest-point search that stops where a surface meets its axis now goes on from another meridian. It used to run past the end of the sweep and could land on a double of the point.

**Proof.** `crates/catallax-mesh/tests/pole_caps.rs` cuts balls at eight distances from the pole, from 0 to 0.01 rad, with the rim in one or two parts, above and below the cut, as a sphere and as a sweep.

| The same test run on main and here | Before | Now |
| --- | ---: | ---: |
| Sphere, drawn from the file: refused | 15 of 32 | 0 |
| Sweep, drawn as opened: round face left out | 12 of 32 | 0 |
| Sphere, drawn as opened: wrong | 0 of 32 | 0 |

## The 422 files of the 3D Builds set

890 bodies at 20 million work units.

| | Before | Now |
| --- | ---: | ---: |
| Bodies that open and draw with no face left out | 890 | 890 |
| Bodies with a definition | 888 | 890 |
| Exact bodies | 39 | 38 |

One body is worse. Body 4 of `tur-009` was exact and now opens within a tolerance. Body 0 of that file has the hollow. It was refused before any proof was tried and now gets the same attempts as any solid. On `tur-004`, the same body alone, those take 8.6 million units more, and here they leave too few for body 4. It still opens, draws, saves and takes a face edit.

## What still refuses

Moving a flat face by 0.1 mm works on 245 of 2,020 sampled flat faces of these files, with a hollow or without. 1,129 refuse because the corners of the face are not ones the editor can rebuild, and 206 because a blend beside the face cannot follow. The flat faces sampled on the two hollow valve bodies refuse for such reasons too, so on those two parts the feature finder works and moving a flat face does not yet.
