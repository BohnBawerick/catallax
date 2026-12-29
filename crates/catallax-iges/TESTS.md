# Coverage inventory

- Public box, bored plate, P2 collar, cylinder and conical frustum: deterministic
  bytes, face counts, shared topology, retained exact supports.
- Public sketch/revolve cylinder and cone 90/180/270-degree sectors: deterministic
  shared topology without extra seams or vertices. Opposite cone axes and inner
  reversed faces; exact recharting through a seam while reversing all edges and
  circle reference rays; independently decoded finite, closed pcurve rectangles.
- Native imports: base IGESToBRep without healing; valid solids, exact surface
  kinds, original face counts, two edge uses, shared seams, MM units and signed
  orientation/volume diagnostics. Additional rounded box and rationally posed
  cylinder. Both OCCT 7.8 and 8.0 are exercised independently of the writer.
  Sector imports also check finite angular/slant domains, matching native curve
  ranges and sampled pcurve orientation/compatibility. Sampling and signed volume
  remain numerical diagnostics, separate from the whole-domain certificate.
- Bound controls: nonterminating rational dimensions, independently decoded
  emitted vertices, inclusive acceptance at the rational report bound, rejection
  below it, composition of cone trim and common-scale errors, unchanged sink.
  Scaled finite cones explicitly add angular, slant and common-scale errors and
  exercise inclusive acceptance and refusal below the reported bound.
- Refusals: sphere/torus surfaces, uncovered cone angle, zero proof allowance,
  invalid options. No partial bytes on any geometric refusal.
  Uncovered sector cone slopes and apex sectors refuse with the face named
  in the detail, and preserve a prefilled sink.
- Readable numbers: blocks, cylinders, cones, spheres and tori on planes with no
  simple direction write no number longer than a reader's buffer, and
  `tools/step-regressions/test_iges_planes.py` judges arcs and spheres there by
  volume in OpenCASCADE.
- Rounded values: a 45-degree sector and an irrational translation are written
  with a nonzero stated bound, and a zero tolerance refuses them. Gears, a belt,
  cams and random outlines are exchanged in
  `catallax-app/tests/mixed_profiles.rs`.
- Retention: STEP bytes and reports unchanged before/after IGES for all three
  requested fixtures; frozen-base CLI output is also compared externally.

- Spline faces, sheets and face styles: the IGES exchange cases in
  `catallax-import/tests/iges_exchange.rs` are written with `write_iges` and
  read again with the same bodies, kinds, faces and measures; colours and
  levels round-trip through `write_iges_styled` onto the same faces, and body
  names round-trip through `write_iges_styled` and `read_iges_names`.

- Outlines and hollows: notched, windowed and split cylinder faces and sealed
  hollows go out and come back with the same volume, in
  `catallax-features/tests/import_iges.rs`.

Remaining coverage includes arbitrary cone half-angles, and sphere and torus
faces with a boundary. These are fail-closed limitations; no test
asserts full support for those families. Native read-back is an explicit separate
command, not a skipped success in the default Rust suite.
