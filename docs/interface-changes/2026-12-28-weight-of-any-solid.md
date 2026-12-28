## 2026-12-28: the weight of any closed solid

Pieces: 6 (measurement), 8 (STEP import)

Change: new `catallax_measure::weigh`. `weigh_body`, `weigh_numerical` and `weigh` give the volume, area, centre of mass, inertia and each face's area and middle of a closed solid, each with a stated error. `catallax_import::tolerant::edit::weigh_opened` and `EditSolid::weigh` do so for opened and edited solids. A body of another kind implements `Carrier` for its surfaces and `Path` for its curves.

The `Accuracy` of a centre of mass and of an inertia tensor is now held to the size of the whole, no longer to each number by itself. The coordinates of a centre may be as wide as `relative` times the largest coordinate plus the size of the solid, and the entries of a tensor as wide as `relative` times its largest entry. With a `relative` of 0 only `absolute` counts. `mass_properties`, `volume_area_centroid`, `centroid`, `inertia` and the properties of offset prisms follow it.

`Accuracy::allowed_width`, `of_centre` and `of_tensor` give this rule to anyone who judges or prints such numbers. The command line tool uses them.

A solid read from a file for editing has each shell turned the way its place asks: outward in the open or in a hollow, inward in material. The file's own flags no longer decide it. That holds for one shell alone too, and for every solid that opens by the numerical checks.

Healing turns a loop alone where the loops of a face are at odds with its neighbours and its normal is right. It records `boundary_reversed` for each bound then, and `face_reversed` only where the normal turns too. It turned both before. `SplineSupport::fitted` gives the distance of a fitted carrier from its surface.

Why: only an exact solid could be measured, so an application had to weigh every other one from its triangles. And a coordinate or product of inertia that is exactly zero was asked for to 1e-30 mm, whatever the size of the part. That took most of the time of a proof.

Migration: call `weigh_body` where a number is shown, and `mass_properties` where a proof is asked for. A caller that needs a coordinate near zero closer than the size of the part allows asks with a `relative` of 0 and the `absolute` it needs.
