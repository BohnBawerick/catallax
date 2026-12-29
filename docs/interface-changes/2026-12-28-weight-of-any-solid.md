## 2026-12-28: the weight of any closed solid

Pieces: 6 (measurement), 8 (STEP import)

Change: new `catallax_measure::weigh`. `weigh_body`, `weigh_numerical` and `weigh` give the volume, area, centre of mass, inertia and each face's area and middle of a closed solid, each with a stated error. `catallax_import::tolerant::edit::weigh_opened` and `EditSolid::weigh` do so for opened and edited solids. A body of another kind implements `Carrier` for its surfaces and `Path` for its curves.

The `Accuracy` of a centre of mass and of an inertia tensor is now held to the size of the whole, no longer to each number by itself. The coordinates of a centre may be as wide as `relative` times the largest coordinate plus the size of the solid, and the entries of a tensor as wide as `relative` times its largest entry. With a `relative` of 0 only `absolute` counts. `mass_properties`, `volume_area_centroid`, `centroid`, `inertia` and the properties of offset prisms follow it.

`Accuracy::allowed_width`, `of_centre` and `of_tensor` give this rule to anyone who judges or prints such numbers. The command line tool uses them.

`ParsedStep` puts the marks of every solid right as it reads a file, also of a surface model whose faces close: the sense of each face and the flags of its bounds say then where the faces lie. `ParsedStep::turned_faces` and `OpenedStep::turned_faces` list the faces that the file had the wrong way round. Healing finds nothing left to turn on them, so it no longer records `face_reversed` or `boundary_reversed` for them.

`ParsedStep::unsure_side` and `OpenedStep::unsure_side` name a face where nothing says for sure which side is material. New refusal: `measure.side-not-sure` for the weight of such a body. `Solid` has a new field `unsure` with the same face. Such a solid can still be read, drawn and checked for faces that cross. No exact body is built of it. `UnsureSide::only_marks` says whether the faces do bound a solid and only the marks leave it open. Such a solid is refused as not a solid, with the face. Of any other, the build first names the fault it meets, such as two faces that cross. Opened, the body stays within its tolerance. `OpenedStep::prove` refuses it with the face, and `BodyOutcome::proof_left` is false, since no allowance changes that. A body that was too much to look at while its file opened, or that closes only once it is sewn, is looked at before it is proved or weighed.

`read_step`, `read_step_assembly`, `read_step_pmi` and `patch_step_pmi` see the same marks, so an exact import, a part of an assembly and an item on a face no longer depend on what the file says of a side. A body that an assembly places more than once has its turned faces listed for each place.

A written result with a face marked the wrong way round is refused. `SplineSupport::fitted` gives the distance of a fitted carrier from its surface.

Why: only an exact solid could be measured, so an application had to weigh every other one from its triangles. And a coordinate or product of inertia that is exactly zero was asked for to 1e-30 mm, whatever the size of the part. That took most of the time of a proof.

Migration: call `weigh_body` where a number is shown, and `mass_properties` where a proof is asked for. A caller that needs a coordinate near zero closer than the size of the part allows asks with a `relative` of 0 and the `absolute` it needs.
