# SSI corpus scores

This scores Catallax's surface intersection on the public SSI corpus,
<https://github.com/jyviko/ssi-corpus> (MIT OR Apache-2.0). The corpus has 119
surface pairs with exact truth and its own scorer. The scoring tool fetches
the corpus at a pinned commit. See the [third-party record](../../docs/THIRD-PARTY.md#ssi-corpus)
for the vendored regression input.

```sh
python3 -B tools/ssi-corpus/run.py --out /tmp/ssi-scores
```

Each run gets a scratch folder under `target/ssi-corpus` for its corpus
checkout and Cargo build. The four poses use the same private runner
executable. The script runs the corpus's `scoring/score.py` once per pose and
removes the scratch folder when the run ends. The scorer uses the same
Python 3 interpreter in isolated mode. Install
NumPy and SciPy in that interpreter's virtual environment or system
site-packages. Isolated mode ignores user site-packages. The scorer reads its
worker count from `SSI_JOBS`. Catallax must have a clean tracked tree. `--out` must be a new folder.
It gets `summary.json` and `summary.md` only after all 119 pairs have a result
in each of the four poses.

## What the runner does

`crates/catallax-intersect/examples/ssi_case` follows the corpus's runner
contract. The supported invocation is `ssi_case <case.json> gsi 1e-6 <out.json>`.
Other modes and tolerances exit with status 2 before writing the output file.

1. For kernel construction, it reads numbers as exact rationals from the
   written decimals, so 0.1 is 1/10.
   A frame's normal is the exact cross product of its two axes.
   In `c2_cones_tangent_ruling`, the slope is the exact ratio of the absolute
   x and z components of each written x-axis, which gives an exact shared
   ruling. The four other cone pairs use 30-degree half angles. The runner
   uses the rational slope 0.5773502691896257 to approximate their irrational
   slope and sets `catallax.approximated_input` to true. Trimming uses the
   same slopes rounded to doubles. Spline pairs use
   `RationalAtlas` for both operands. An open spline paired with an analytic
   surface tries `RationalPatch` first. The runner takes spline closure from
   the corpus's own declarations: each surface's label and the case. Where closure is unspecified, distinct exact
   corners on opposite clamped ends establish an open direction. Unresolved
   closure or a seam the exact control net cannot represent is a runner input
   error. Before the pose, chart admission and work allowance, the runner
   checks declared seams and interior knots whose multiplicity reaches the
   degree. This check uses the original spline for both mixed and spline-only
   pairs. If it finds a break in tangent-plane continuity (G1), the runner
   reports `runner.input`. Because the interior join check starts at knot
   multiplicity equal to the degree, a spline with a vanishing derivative at a
   simple knot may receive a chart-regularity refusal. No pinned operand has
   such a knot.
2. It intersects the two whole surfaces the way the Boolean does: the plain
   pair first, then the traced proof for pairs that need one. The work
   allowance is fixed at 100,000,000 units and recorded in both summaries.
3. It samples each answer curve. Lines, circles, ellipses and hyperbola
   branches use their closed forms. Other supported curves use Catallax's
   certified trace. The sampler bisects intervals when the midpoint deviates
   from the chord midpoint by more than 1e-6 of the smaller patch's bounding
   radius or the chord exceeds 1e-2 of that radius. It subdivides at most 18
   levels beyond its initial samples.
4. It clips straight lines and straight coincidence edges against exact plane
   bounds and cylinder or cone heights before sampling. A clip can be empty,
   a point, or a segment. The runner applies the exact inverse pose to clipped
   points and segment endpoints before narrowing the coordinates to doubles.
   Coordinates proven to be zero stay zero. For the remaining trim checks,
   it uses doubles and the corpus's patch conventions. It bisects sampled
   intervals that straddle a patch boundary. An intersection arc inside both
   patches that is shorter than the display sample spacing may be missing from
   the drawing, though no pinned case has such an arc. For coincident planes,
   cylinders and spheres, it draws the overlap boundary. Other coincidence
   forms yield a runner error. Spline control nets supply bounds for sampling.
   The runner deduplicates point contacts and leaves contacts it finds on a
   surviving polyline out of the `points` array.

Catallax answers for the whole surfaces. The runner draws and trims the
answer, so a "wrong" pair can also be a runner fault. Read the flag before
blaming the kernel.

## Poses

`CATALLAX_SSI_POSE` places both surfaces before Catallax sees them. The runner
maps its output back, so the corpus's own truth grades every pose.

| Pose | Map |
| --- | --- |
| `as-given` (default) | none |
| `moved` | shift by (125.4, -80.2, 40.6) |
| `turned` | the exact rotation of the unit quaternion (4, 1, 2, 2) / 5 |
| `scaled` | scale by 25.4 |

## Outcomes

The scorer grades at approximation tolerance 1e-6, the setting of the
corpus's published reference results. Each pair gets one outcome per pose.

| Outcome | Meaning |
| --- | --- |
| answered | Catallax answered and the scorer passed it. |
| refused | Catallax refused, with the refusal code. `work-limit` means the allowance ran out. A refusal is never counted as an answer, even where the case expects no intersection. |
| wrong | Catallax answered and the scorer failed it: INCOMPLETE, WRONG TOPOLOGY or INACCURATE, with the scorer's first flag. |
| crashed | The runner died or passed the scorer's 300 s limit. |
| runner error | The runner could not read or represent the case, or could not draw what Catallax answered. The code starts with `runner.`. |

If drawing fails after Catallax answers, the direct runner reports
`runner.drawing`. Its JSON keeps `catallax.answer` and `catallax.exact`,
omits `catallax.refusal`, and returns empty `curves` and `points` arrays.

After an intersection attempt, the direct runner reports charged work in
`catallax.work` and work returned to the allowance in `catallax.refunded_work`.
`summary.json` records charged work and time when the runner reports them.
Both summaries list outcome changes and which poses use more than 10% more
charged work than the as-given pose for each pair.
Both summaries count and label pairs with approximated input. The JSON records
one approximation flag per pair, or `null` if the runner never reported one.

In `y23_t6_ex4_tangential_point`, the written decimals separate the surfaces
by about 5.9e-17 at the stated contact. The report records an exact disjoint
answer for this pair as `runner error` with code `runner.input`. To save the raw
disjoint answer, run the example directly on a copy of the pinned case.

```sh
ssi_case y23_t6_ex4_tangential_point.json gsi 1e-6 out.json
```

## Tracer candidates

`catallax-trace` is the ported SMLib tracer. Catallax uses its output only as
unproved candidates, so the scores above say nothing about the tracer itself.
A second runner grades those candidates the way the corpus grades SMLib.

```sh
python3 -B tools/ssi-corpus/candidates.py --out /tmp/ssi-candidates
```

`crates/catallax-intersect/examples/ssi_candidates.rs` reads a case's NURBS
nets and planes as written decimals rounded to doubles, runs the tracer at the
approximation tolerance 1e-6 and samples each returned curve at 2,001
parameters. It passes no exact layer. A pair with an analytic cylinder, cone,
sphere or torus is not traced: Catallax answers those in closed form before
any trace.

The script scores the traced pairs twice. `CATALLAX_SSI_FIXES=none` gives the
candidates of the pinned SMLib. `CATALLAX_SSI_FIXES=all` turns on every fix
ported from the SolidCraft fork (`TraceFixes::all()`). `--each` also scores
each fix alone. `summary.md` lists the two main verdicts for each pair. The verdicts are the corpus scorer's: PASS, INACCURATE,
WRONG TOPOLOGY, INCOMPLETE, ERROR and CRASH. ERROR means the trace failed.
