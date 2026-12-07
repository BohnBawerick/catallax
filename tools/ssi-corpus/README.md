# SSI corpus scores

This scores Catallax's surface intersection on the public SSI corpus,
<https://github.com/jyviko/ssi-corpus> (MIT OR Apache-2.0). The corpus has 119
surface pairs with exact truth and its own scorer. It is fetched at a pinned
commit and never copied into this repository.

```sh
python3 -B tools/ssi-corpus/run.py --out /tmp/ssi-scores
```

The script checks out the corpus under `target/ssi-corpus`, builds the runner
(`cargo build --release -p catallax-intersect --example ssi_case`), and runs the
corpus's `scoring/score.py` once per pose. The scorer needs Python 3 with numpy
and scipy. Pass `--runner` to use a runner you built, `--pose` to pick poses,
`--cases` for a case glob such as `'c1*'`, and `--jobs` for parallel cases.
`--out` must be a new folder. It gets `summary.json` and `summary.md`.

## What the runner does

`crates/catallax-intersect/examples/ssi_case` follows the corpus's runner
contract: `ssi_case <case.json> <mode> <tol> <out.json>`.

1. It reads each number as the decimal written in the file, so 0.1 is 1/10.
   A frame's normal is the exact cross product of its two axes. A cone's slope
   is the decimal of the double tangent of its half angle. A NURBS patch becomes
   a `RationalPatch`, or a `RationalAtlas` when the patch closes on itself or
   the single patch is not proved.
2. It intersects the two whole surfaces the way the Boolean does: the plain
   pair first, then the traced proof for pairs that need one. The work
   allowance is 100,000,000 units, the command line's default. Set
   `CATALLAX_SSI_WORK` to change it.
3. It samples each answer curve. Lines, conics and parabola or hyperbola
   branches use their closed forms. Other curves use Catallax's certified
   trace. Sampling stops when the chord sag is under a millionth of the
   smaller patch's size.
4. It trims the samples to the two finite patches in doubles, with the
   corpus's own patch conventions. Each boundary crossing is found by
   bisection on the curve. A coincident pair is drawn as the boundary of the
   overlap.

The answer and its topology are Catallax's. Steps 3 and 4 are the runner's,
in doubles, so a "wrong" pair can also be a runner fault. Read the flag before
blaming the kernel.

## Poses

`CATALLAX_SSI_POSE` places both surfaces before Catallax sees them. The runner
maps its output back, so the corpus's own truth grades every pose.

| Pose | Map |
| --- | --- |
| `as-given` | none |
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
| runner error | The runner could not read the case, or could not draw what Catallax answered. Its code starts with `runner.`. |

`summary.json` also records the work and time of every pair, and lists the
pairs whose outcome differs between poses.
