# Gears, belts and other spline outlines saved as STEP and IGES

A gear of 17 to 100 teeth has built as an exact solid since
[mixed profiles](../interface-changes/2026-12-25-mixed-curve-profiles.md), and
could not be saved. STEP refused `step.unsupported-geometry` and IGES refused
the surface kind `BSpline`. So did a block with one spline side.

## Root cause

STEP: the writer had no form for the wall of an extruded polynomial span. The
one exact spline writer takes a closed prism of three faces, whose side is a
fitted offset of an ellipse, and no other body.

IGES: the same gap, and a second one behind it. The writer kept every value
exact, by one common scale that turns each fraction into a finite decimal. A
radius, a direction or an arc's end at a general angle is no fraction, so any
arc that did not end on a quarter turn refused. Every gear, cam and belt has
such arcs.

## The class and the method

The class is every body with an extruded polynomial span among its faces:
whole or cut along or across the sweep, beside lines, arcs and other walls,
with holes, hollows and several lumps, at any pose.

- A wall is a tensor surface of degree one along the sweep. Its points blend its
  controls convexly, so the largest rounding of a control bounds the whole face
  (the convex hull property; Piegl and Tiller, *The NURBS Book*, section 3.4).
- An edge across the sweep is the wall's own span moved along the sweep, control
  by control. It is written as the part of that polynomial between the edge's
  vertices, by blossoming (Farin, *Curves and Surfaces for CAGD*, chapter 4). The
  part is exact; its bound adds the span's speed times the rounding of the two
  end parameters. The edge's place on the wall is the same construction in the
  wall's parameters.
- An edge along the sweep stays a line. The wall's second parameter runs over
  the sweep's length, so the line has one parameter in space and on the wall.
- IGES keeps the common scale where the values are short fractions. Any other
  value is rounded to 25 digits, and the report's bound grows by what that can
  move ([README](../../crates/catallax-iges/README.md#rounded-values)).
- One function gives every number its IGES text, in at most 40 significant
  digits, and its rounding joins the bound. A reader copies a number into a short
  buffer. OpenCASCADE's cuts off after about fifty characters, and what is lost is
  the exponent: `7.84…E-33` in 49 digits reads as 7.84. Slots, rounded
  rectangles and spheres on planes with no simple direction then lost up to a
  sixth of their volume and still read as valid. The finished file is read back
  and refused if a longer number is in it.

A wall edge that is neither kind refuses `step.unsupported-geometry`, and both
writers name the face and the step that made it.

## What it replaces

- The numerical STEP file the command line fell back to for these bodies. The
  exact writer now answers first, with a bound on the whole file.
- The four-edge rule for trimmed cylinder and cone faces in IGES, and its rule
  that arcs end on quarter turns.
- A private copy of the Bernstein restriction in the spline fillet writer.
- A repeated zero test in the decimal writer. A coordinate that is an exact
  algebraic zero is now settled before the writer asks for more digits. Before,
  each request asked for more than the last, and a part cut through its spline
  walls at `x = 0` used up 400,000,000 work units on one number.

`write_spline_prism_step` stays. Its side is a closed, fitted B-spline that is
no extruded polynomial span of the class above, and its file carries proofs of
smooth joins and of the full solid that the certified exchange publishes.

## Proof

Every part is written to both formats in
[mixed_profiles.rs](../../crates/catallax-app/tests/mixed_profiles.rs), each within
1e-7 mm, and read back by our own reader with the same faces. Each file was also
read by OpenCASCADE 8.0.1, each in its own process: valid, the same faces and
solids, and a volume within a millionth of the measured one. The largest
difference over the files was 1e-8 mm3.

| Part | Faces | STEP bytes | IGES bytes |
| --- | --- | --- | --- |
| Line, arc and spline | 5 | 7,886 | 12,231 |
| Cam with a keyed bore | 10 | 20,713 | 32,076 |
| Toothed belt, 40 teeth | 86 | 196,920 | 257,823 |
| Gear, 17 teeth | 274 | 765,305 | 831,384 |
| Gear, 20 teeth | 322 | 904,097 | 976,293 |
| Gear, 48 teeth, keyed bore and six web holes | 780 | 2,229,923 | 2,383,911 |
| Gear, 100 teeth | 1,602 | 4,615,451 | 4,884,219 |
| Block round a closed spline hollow | 10 | 11,782 | 20,088 |
| Part cut in two through its spline walls | 10 | 15,030 | 19,683 |

The parts that did not lead to the change are the belt, the hollow, the parted
solid, a leaning part and its mirror image, eight round cuts through walls of
either degree, and six random outlines of lines, arcs and splines with random
holes. [test_spline_walls.py](../../tools/step-regressions/test_spline_walls.py)
keeps an OpenCASCADE check of both formats on a toothed part with a keyed bore,
web holes and a leaning plane. That part found a case the others missed: many
short fractions with one very long common denominator, which IGES now rounds.
[test_iges_planes.py](../../tools/step-regressions/test_iges_planes.py) keeps slots,
rounded rectangles, quarter and half discs and spheres on four planes with no
simple direction, judged by their volume in OpenCASCADE.

OpenCASCADE's low-level IGES transfer, without the repair its reader does by
default, marks 267 of 299 random tilted arc parts invalid. It works out an arc's
end angles again from the corner points in double precision and then compares them
exactly with the range on the cylinder. Every edge it rejects has such a gap, of at
most 5.4e-14 radians. Files its own writer makes of the same 299 parts fail that
check every time, so it says nothing about the file. With the default repair all
299 are valid and have the right volume.

On one Linux PC (release build, one run) the 100 tooth gear was written to
STEP in 1.6 s and to IGES in 0.9 s. Its proven STEP bound is 1.5e-13 mm.

## Recorded answers

One of the 477 earlier answers and none of the 24 rebuild answers moved. Replay
212, two spheres joined, cut by a block and kept inside a cylinder, refused
`numbers.operation-budget`: one vertex coordinate that is exactly zero took
76,451,043 units in the decimal writer. It is now answered. Settling the zero
first writes that vertex for about 2,500 units, and the whole STEP file for
1,122,365. OpenCASCADE reads the file as valid with 10 faces and 3.5781284908 mm3,
within 2e-10 of the exact volume.

## Limits

- Our reader opens the small whole-walled parts as exact solids and the others,
  gears included, as solids with a stated tolerance.
- Our IGES reader does not read hollow solids, and does not build a solid from
  a wall that a cut trimmed. OpenCASCADE reads both.
- A round face that crosses its cylinder's own seam is written to STEP in two,
  as before.
- A 100 tooth gear takes 7,920,048 units of STEP work and 10,994,478 of IGES work,
  of the application's 100,000,000. [Cheaper plane cuts](step-write-work.md) took
  the STEP work down from 59,532,978.
