# Edges of no length

A surface may close in a point: a ball at its poles, a cone at its tip, an apple where it meets its axis. A system that keeps its faces in u and v has an edge there, which is a line in u and v and one point in space.

ISO 10303-42 has no such edge. The extent of an `edge` and of an `edge_curve` is finite and above zero (5.5.4 and 5.5.5), and the topology of a file is that of real space (5.2.2). OpenCASCADE's writer leaves these edges out (`TopoDSToStep_MakeStepWire`, 7.8). Its reader puts them back from the surface.

- The tolerant writer wrote one as an `EDGE_CURVE`, and the reader counted it as an edge with one face beside it. The shell was then open, and the part came back as loose surfaces. The writer now writes none.
- Files of other systems may still have them. The wire stage takes every edge that is no longer than the initial uncertainty out of its loops before the shell is counted: by the ends of a line, the radius of a circle or an ellipse, and the control points of a spline or a polyline. It may have one vertex or two. Before, only short lines on flat faces were taken out.
- Two faces that meet in nothing but such an edge keep it.
- A file that records its tolerance is read as written. It now gets its pole edges like any other. Where two edges meet at a pole, the loop turns by what the file wrote between them, also when the file's copies lie on another turn.

**Proof.** 100 parts made by OpenCASCADE 8.0 close at a pole: balls whole and cut, cones, apples, lemons and turned splines, as they are and as splines, upright and turned. Edges of no length were then written into them as a spline of two or four points, a line, a circle, a polyline and a trimmed line, at poles, at other corners, shared by two faces, and between two vertices at one place.

| | Before | Now |
| --- | ---: | ---: |
| Made parts that open: open again from their own saved file | 58 of 96 | 96 of 96 |
| With edges of no length: open as solids | 216 of 1,532 | 1,532 of 1,532 |
| Of those, open again from their own saved file | 98 of 216 | 1,532 of 1,532 |
| Saved made parts OpenCASCADE reads as one valid solid | 95 of 96 | 96 of 96 |
| Bodies of the 422 files of the 3D Builds set: open again from their own saved file | 882 of 890 | 889 of 890 |

1,478 of the files with such edges have the faces, volume and area of the part without them. The other 54 are one cone cut beside its tip, which opens exact without such an edge and cannot be drawn then, so there is nothing to compare. All 890 bodies of the public files open as they did, with the same faces, volume, area and tolerance, for 0.014 percent more work.

The body that still does not open again, `nir-008`, is saved as 71.5 MB from a source of 4.4 MB. Reading costs a unit a byte, and 20 million units do not reach its topology. With 400 million it opens again with all 1,562 faces.
