# Edges of no length

A surface may close in a point: a ball at its poles, a cone at its tip, an apple where it meets its axis. A system that keeps its faces in u and v has an edge there, which is a line in u and v and one point in space.

ISO 10303-42 has no such edge. The extent of an `edge` and of an `edge_curve` is finite and above zero (5.5.4 and 5.5.5), and the topology of a file is that of real space (5.2.2). OpenCASCADE's writer leaves these edges out (`TopoDSToStep_MakeStepWire`, 7.8). Its reader puts them back from the surface.

- The tolerant writer wrote one as an `EDGE_CURVE`, and the reader counted it as an edge with one face beside it. The shell was then open, and the part came back as loose surfaces. The writer now writes none.
- Files of other systems may still have them. The wire stage takes every edge that is no longer than the initial uncertainty out of its loops before the shell is counted. What counts is the edge's own part of its curve, between its vertices, as the passes that follow read it: a little of a large circle is such an edge, the rest of that circle is not. It may have one vertex or two. One vertex on a closed curve is a whole turn, so a tiny trim of a circle with one vertex is still the circle. Before, only short lines on flat faces were taken out.
- Two faces that meet in nothing but such an edge keep it.
- A file that records its tolerance is read as written. It now gets its pole edges like any other.
- Where two edges meet at a pole, any angle is the same point, and a file may write each u/v curve on a turn of its own or leave it out. The face says how far its loop turns there: the face lies on one side of the loop, so the loop goes one way along the pole, by more than nothing and at most a whole turn. The pass that opens a file already had this rule. The pass that measures a file and the one that takes a recorded tolerance now share it. They used the angles as the file wrote them.

**Proof.** 100 parts made by OpenCASCADE 8.0 close at a pole: balls whole and cut, cones, apples, lemons and turned splines, as they are and as splines, upright and turned. Edges of no length were then written into them as a spline of two or four points, a line, a circle, a polyline and a trimmed line, at poles, at other corners, shared by two faces, and between two vertices at one place.

| | Before | Now |
| --- | ---: | ---: |
| Made parts that open: open again from their own saved file | 58 of 96 | 96 of 96 |
| With edges of no length: open as solids | 216 of 1,532 | 1,532 of 1,532 |
| Of those, open again from their own saved file | 98 of 216 | 1,532 of 1,532 |
| Saved made parts OpenCASCADE reads as one valid solid | 95 of 96 | 96 of 96 |
| Bodies of the 422 files of the 3D Builds set: open again from their own saved file | 882 of 890 | 889 of 890 |

1,478 of the files with such edges have the faces, volume and area of the part without them. The other 54 are one cone cut beside its tip, which opens exact without such an edge and cannot be drawn then, so there is nothing to compare. All 890 bodies of the public files open as they did, with the same faces, volume, area and tolerance, for 0.011 percent more work.

At the poles, 768 files of a ball wedge were measured and 324 of them taken at a recorded tolerance, with its u/v curves each on a turn of its own or left out, the loop started at each edge and the face looking out or in. In all of them the loop turns by the wedge's angle.

The body that still does not open again, `nir-008`, is saved as 71.5 MB from a source of 4.4 MB. Reading costs a unit a byte, and 20 million units do not reach its topology. With 400 million it opens again with all 1,562 faces.
