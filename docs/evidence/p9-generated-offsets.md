# P9 evidence: a generated set of spline offsets with fold proofs

Roadmap step 6.3, item P9, first half of the done-when line: "a generated set
of spline faces offsets within the stated tolerance with a whole-face bound".
The [certified spline offset](../SURFACE-BODIES.md#certified-spline-offset)
gives the whole-face position bound. This change adds the
[fold test](../SURFACE-BODIES.md#fold-test), which proves that every offset
up to the requested distance is regular, and encloses the fold radius.

## The set

[offset_generated_set.rs](../../crates/catallax-topology/tests/offset_generated_set.rs)
draws 100 sheets from a fixed seed, so every run sees the same set. Each
sheet sits near a 20 mm square grid. The controls move up to 1/4 mm across
it and up to 3/2 mm along it either way.

| Layout | Sheets |
| --- | --- |
| one bicubic span | 48 |
| one biquadratic span | 12 |
| one biquadratic span, weights between 7/8 and 9/8 | 12 |
| bicubic, two by two spans | 12 |
| cubic by quadratic, one by two spans | 10 |
| biquadratic, two by two spans | 6 |

Each sheet is offset by 1 mm both ways at a tolerance of 1/100 mm. For each
offset the test requires:

- the fold test to pass, with the fold radius enclosure above 1 mm;
- the certified offset to return a whole-face bound at or under 1/100 mm.

At 25 parameter points per offset, including the edges and knots, the test
evaluates the source with its own Cox-de Boor basis, not the library's nets.
It then checks three things there:

- the fitted net lies within its bound of `S + d N`;
- neither principal factor `1 - d k` is zero or negative, from the shape
  operator;
- the fitted net's normal points the same way as the source's, so the fit has
  not folded over.

## Results

The run took 144 s on four threads of a loaded 32-core build host.

| Layout | Offsets | Largest bound (mm) | Tightest sampled fold radius (mm) | Most fold-test work | Most fit work |
| --- | --- | --- | --- | --- | --- |
| bicubic | 96 | 0.009974 | 47.196 | 707,248 | 10,134,116 |
| biquadratic | 24 | 0.009555 | 88.238 | 133,326 | 1,596,739 |
| rational biquadratic | 24 | 0.009973 | 47.564 | 3,948,826 | 37,512,745 |
| bicubic, two by two spans | 24 | 0.009811 | 11.899 | 2,906,704 | 102,569,336 |
| cubic by quadratic, one by two spans | 20 | 0.009997 | 20.566 | 633,036 | 200,012,024 |
| biquadratic, two by two spans | 12 | 0.009962 | 16.934 | 575,984 | 395,677,403 |

All 200 offsets pass. The test gives each fold test and each fit 1G of work,
2.5 times the most any of them used.

[an_offset_past_the_fold_radius_refuses](../../crates/catallax-topology/tests/offset_generated_set.rs)
checks the other direction. A quarter of a near-unit cylinder proves its offset
by 1/2 mm towards the axis and refuses at 3/2 mm with
`surface-body.offset-may-fold`. Away from the axis it proves 3/2 mm and samples
no fold radius, since the face curves away from that side.

## Limits

The fold test is local. It proves that no offset folds or cusps, but two
distant parts of one face can still offset onto each other. Numerical
admission does not check for that, so a solid built from an offset needs its
own separation proof.

The set leaves out rational bicubic sheets. A survey of 48 sheets at the same
grid found that the fold test passes on them in 1 to 4 s. The existing offset
fit exhausts a 200M allowance on three of the four rational one-span bicubic
sheets and on all four rational two-by-two bicubic sheets. That is a cost of
the fit, which this change leaves as it was.
