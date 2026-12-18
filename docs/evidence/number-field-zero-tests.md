# Number-field zero tests

The 5 degree tapered frustum cases of ROADMAP 6.9 (P17) spent the whole
100,000,000 work allowance on a few sign decisions. Each held the cosine of
5 degrees, a root of the degree 12 polynomial
`4096x^12 - 12288x^10 + 13824x^8 - 7168x^6 + 1680x^4 - 144x^2 + 1`, under
three square roots, with rational coefficients of up to 1,017 bits. Most were
exact zeros, such as a point found on the cone tested against the cone.
Refinement cannot prove a zero. The height bound of `height.rs` for one such
decision is 207 bits times degree 96, past the 16,384-bit precision limit, so
the decider had no zero proof short of an annihilating polynomial, and building
that one took the rest of the allowance. Refinement alone would not have
helped either: on one 121-node decision it cost 0.54M at 256 bits, 26M at
1,024, 196M at 2,048 and 1.5G at 4,096, because bisecting the root costs about
the cube of the precision.

`crates/catallax-numbers/src/number_field.rs` decides these signs with
modular zero tests and a height bound. The module documentation gives the
method and the soundness argument; this page gives the evidence.

## Method

The method computes the value in a tower of real quadratic extensions over
the base ring `B = Q[t_1, ..., t_m]/(P_1, ..., P_m)`, one generator per distinct
algebraic leaf. As in `tower.rs`, the sign of `a + b sqrt(r)` comes from the
signs of `a`, `b` and the norm `a^2 - b^2 r`, so it is the sign at the real
square roots even when a radicand is a square in the field below. When every
base coefficient of a tower element is zero, the element is zero for every
choice of square roots, and no norm is needed.

It never expands a base element into coefficients. Each base element is a node
of a straight-line program over the generators and rationals, and equal
operations share a node. A 64-bit enclosure settles most signs. Otherwise the zero test reduces
the program modulo primes just below 2^62 (`modular.rs`: a prime table,
Montgomery arithmetic and the residue rings `F_p[t]/(P mod p)`).

- A zero residue modulo `p`, where `p` divides no leading coefficient and no
  denominator and leaves every divisor a unit, puts the value in
  `p (B (x) Z_(p))`. At every place over `p` of every residue field of `B`
  the value then has absolute value at most `1/p`, so by the product formula
  zero residues modulo primes whose `log2` add up past the value's height prove
  it zero. The degree of the field cancels, because the whole prime divides
  the value, not one prime ideal over it.
- The height bound is the smallest of three: the rules of `height.rs`; the
  same rules on the value's numerator, the value times the numerators of the
  divisors it went through, which counts a shared denominator once; and an
  archimedean bound, the logarithm of the largest conjugate of the numerator
  scaled to an algebraic integer, with each root's modulus bounded by
  Fujiwara's bound after four Graeffe root-squaring steps.
- A residue that is a unit modulo `p` proves the value nonzero, and
  refinement of its program then finds the sign.
- A defining polynomial that is not irreducible can leave a value zero at the
  real root but not at another root. No residue is then a unit, and the
  method declines rather than guess.

The method works for any number of algebraic leaves of any degree and any
number of square roots, up to a residue ring of size 64, 8 square-root levels
and 100,000 program nodes. It charges its arithmetic by the decider's limb
rule and takes at most 16,000,000 units, or half the remaining allowance.

## Where the decider tries it

Main's `tower::field_sign` computes exact coefficients over one leaf of
degree three or more. The decider calls it in three places: after the other
exact methods in a sign decision, when a square root's radicand may be zero,
and in `zero_proof` before the separation bound. The modular zero tests now run
first in each of those places, and `tower::field_sign` runs when they decline.
Only an expression with such a leaf and no system coordinate qualifies, as
before, so no other decision changes path.

## The 5 degree cases

Build work at the 100,000,000 allowance, from
`cargo test --release -p catallax-features --test extrusion_options five_degree -- --include-ignored --nocapture`:

| Case | Main `20084a004` | This branch |
| --- | ---: | ---: |
| Window cut through the widening frustum | 10,846,510 | 10,602,120 |
| Slot past a bore, up to the widening frustum | runs out at 95,068,804 | 24,693,530 |
| Post up to the widening frustum | runs out at 94,980,375 | 14,558,320 |
| Post up to the narrowing frustum | not run, the test stops at the first post | 14,669,632 |
| Either post joined to its frustum | not run | runs out at 100,000,000 |

"Runs out" means the operation allowance refused the next reservation with
that much spent. On main the three tests ran in 0.62 s in all, so the slot and
the post each stopped on one large reservation, not on 95M of arithmetic. The
window cut already built on main through
`tower::field_sign`; the modular zero tests take 244,390 units less.

The slot's test expected the bore's chord band to be subtracted. The tool runs
from the slot's plane across the bore, as in its stock-frustum sibling
`a_slot_past_a_bore_ends_on_the_outside_face`, so the expected volume is the
integral of the full chord band. The build gives 86.876, which matches it.

## Known limit: joining the posts

Each post builds, but the union of a post with its frustum still runs out of
work at 100M. Its sign decisions come from one path. The Boolean probes the
shared cone face (`probed_region::locate`), intersects the probe curve with
the cone (`intersect_curve_surface`), and reduces the polynomial system with
exact coefficients (`algebraic_solve.rs`). Each step of that reduction proves
a coefficient zero. The coefficients hold the probe point's nested square
roots, and many of their zeros hold only at the real square roots, because
`sqrt 6` and `sin 5` both lie in `Q(cos 5)`. Each such proof needs the norms
of up to four levels, about 1,500 bits of height bound and 50 to 170 primes:
0.5M to 4M of work. At a 2,000M allowance the widening join proved 1,608 such
zeros with 1,008M of work, spent 775M on one more that no exact method
settled, and still ran out.

Three changes could close it, none in this change:

- detect a radicand that is a square in the base field and replace its square
  root by that element, so the zeros above become zeros of the base field with
  no norms;
- keep the program and its residues across the decisions of one request, as
  the decider already keeps root enclosures, so each step of the reduction pays
  only for its new terms;
- probe the shared face from points with rational coordinates.

## Measurements

Main `20084a00462ded9492e98a46be0e05f492e7e4fc` against this branch, on a shared build host.

**Census controls.** All 822 published Phase 6 passes ran at the default
20,000,000 allowance and uncapped, opening and export, one kernel thread per
observer. At both allowances all 822 responses are identical: bodies, tiers,
proofs, refusals, export digests and every charged work counter. The refunded
and uncharged counters, which the comparison patches into the observer, did not
change either. Identical charges mean no control decision took the changed
path.

| Allowance | Stage | Charged work | Total work |
| --- | --- | ---: | ---: |
| 20M | Open | 2,396,368,926 | 15,905,410,276 |
| 20M | Export | 358,633,136 | 4,400,221,780 |
| Uncapped | Open | 1,537,763,874,202 | 2,394,812,912,296 |
| Uncapped | Export | 532,094,708 | 6,498,254,588 |

The figures are the same on main and on this branch.

**Rounded STEP probe.** The `rounded_step` example, which the CI paired job
runs on P3 with a 2.5 mm round, writes the same `work.txt`, `answer.step` and
`answer.txt` on both: 193,870 units.

**Deep capability suite.** `tools/capability/manifests/deep.json` ran
against both builds, with the SSI corpus at its pinned commit: 607 job
variants. No kernel outcome, refusal code or check verdict changed, and no
measured value moved. Two variants changed work, both down: the tapered
extrusions `F5-positive` and `F5-negative` in their turned pose, from
35,143,272 and 35,144,423 to 8,704,469 and 8,704,540 units. The decider's
`field_sign` is the only changed path, so their decisions reached it, and
the modular zero tests now answer them before `tower::field_sign`. Total
kernel work fell from 6,412,130,107 to 6,359,251,421 units. No variant used
more work.

**Workspace tests.** `cargo test --release --workspace --no-fail-fast` at
`4066f75b8` ran 576 test binaries: 5,348 tests passed, 38 were ignored and 2
failed. `catallax-boolean`'s `shared_state` test asked for the new prime table
to be listed; the next commit lists it, and the test passes. `catallax-app`'s
`guided_lofts::three_rails_guide_a_chord_to_a_quarter_arc` fails with
`ResourceLimit` at `guided_lofts.rs:606`, the same way on main `20084a004`.

## Tests

`number_field.rs` and `modular.rs` test the identities above at the
decider's default policy: `tan 5 cos 5 = sin 5` and `cos 15 = 4 cos^3 5 - 3 cos 5`
are zero and stay decided with 2^-120 added; `sqrt(2 cos^2 5) - cos 5 sqrt 2`
is zero although it is not zero for every choice of square roots; a reducible
polynomial `(t^2 - 2)(t^3 - 3)` declines a value that is zero at its real root
but not at the others, and decides values prime to it; two cube roots share a
residue ring; a rational coefficient of over 1,000 bits costs under 1M, and the
decider reports such a zero as `ZeroProof::Algebraic`. `extrusion_options.rs` builds
the window, the slot and both posts on 5 degree frustums inside 100M and checks
their volumes against closed forms.

## Rerun

The comparison ran as one job on the build host, from a checkout of this branch,
with `$L` an empty scratch folder, `$base` main and `$head` this branch.

1. Clone each revision with `git clone --shared` into `$L/$rev/src` (the CLI
   build reads the commit from Git) and build `catallax-verify`, the
   `rounded_step`, `ssi_case` and `opened_import` examples with
   `cargo build --locked --release --target-dir $L/$rev/target`. Before
   building, add `work_refunded` and `work_uncharged` next to the three
   `work_used` fields of `opened_import.rs`.
2. Run `rounded_step $L/rstep/$rev` for each and compare `work.txt`,
   `answer.step` and `answer.txt`.
3. Extract the 822 controls (`catallax_checked_solid` is `True` in
   `docs/research/step-census-phase-6/results.csv`) from the pinned public
   archive with `py7zr`, by the eight-digit model ID at the start of each
   member's name, and check each against its `source_sha256`. See
   [the extraction procedure](../research/step-census-phase-6/README.md#rerun-procedure).
4. For each control, revision and allowance (`20000000` and `2^64 - 1`), run
   `opened_import SOURCE SHA256 CAPTURE --work-limit=N` with
   `CATALLAX_THREADS=1`, a 600 s limit and 6,000,000 KiB of address space, 12
   at a time. Compare the `response.json` records whole, then their charged
   and total work by stage.
5. Run `tools/capability/run.py tools/capability/manifests/deep.json` with each
   build's `catallax-verify` and `ssi_case`, the SSI corpus at the commit in
   `tools/capability/data/ssi-corpus-index.json` and `--workers 12`, then
   compare the two `records.jsonl` by job and variant: kernel outcome, code and
   work, and each check's verdict and actual value.
6. Run `cargo test --release --workspace --no-fail-fast` at the head.

The 5 degree numbers come from `cargo test --release -p catallax-features
--test extrusion_options five_degree -- --include-ignored --nocapture` at each
revision. It prints each build's work, or the work spent when a build runs out.
