# Exact B-spline span construction

Adjacent spans in the same U interval reuse the first de Boor pass for the V controls they share. The evaluator keeps one knot window as it advances in u-major order. It can skip spans. The second pass, global parameters, homogeneous coefficients and separately budgeted rational extraction are unchanged.

## 00002175

| Measurement | Before | After |
| --- | ---: | ---: |
| Span construction, seconds | 34.70 | 30.49 |
| Span construction, charged work | 205,428 | 120,513 |
| Uncapped opening, seconds | 256.11 | 240.69 |
| Uncapped opening, charged work | 256,898,620 | 256,420,573 |
| Uncapped opening, peak RSS (KiB) | 1,821,440 | 1,827,068 |

Tracing [native chart construction](../../crates/catallax-import/src/geometry_source/parametric.rs) recorded 110 fitted surfaces and 17,242 span calls. Entity `571` was the hottest: 36.93 s in span construction across 1,938 distinct spans of degree 5 in both axes. The microbenchmark selects that traced entity and unit context `6`, using the native fitting path's spline conversion. It excludes STEP parsing and surface construction from timing.

All ordered coefficients of all four homogeneous polynomials matched byte for byte against main `e7cfc6d58` on that carrier. The regression also compares exact coefficients on unit and varying weights with repeated knots. A hand-derived bilinear surface checks `(sqrt(2)u, v, uv, 1)` on a sparse forward scan.

The matched uncapped run used native-fit revision `cc39aca57` before and after applying the span evaluator. The earlier main could not reach the hot path because its curve fit refused the body. Both uncapped observers built the same one body with identical opening records apart from work. They used the same release configuration, one worker and `u64::MAX` work, and stopped after writing the opening record. Instruction counters were unavailable on the measurement host.

The saved work is from deadline checkpoints on first-pass blends that no longer run. A cached column does not charge for those blends again. The budgeted rational extractor's charges were not changed, and no existing work assertion needed to be repinned.

## Default allowance

Before the forward-only refinement, matched the 822 [frozen P1 controls](../research/step-census-phase-6/README.md) against main `e7cfc6d58` with 20 million work units for opening and the same allowance for export. Body, tier and proof records matched in all 822 cases. The 790 written STEP files matched by SHA-256. The final refinement rechecked the first 39 controls by model ID and `00005387`: all 40 records and 36 written STEP files matched. Neither comparison found a new refusal or a work increase over 10%.

Only `00005387` changed work: native admission fell from 18,031,565 to 18,031,553 units; total opening fell from 19,232,188 to 19,232,176. The 12-unit reduction is from skipped first-pass checkpoints. Export work was unchanged.

## Rerun

Verify the STEP bytes against the [frozen source hashes](../research/step-census/source-hashes.json). Build `catallax-import`'s `span_polynomials` example in release mode and pass the path to the `00002175` STEP file. In the baseline build, use the same example but call `surface.span_polynomials(span, &dec)` in place of the cached evaluator. Pass `--coefficients` in a separate run to compare ordered exact coefficients without timing serialization.

For the capped comparison, use the unmodified `opened_import` observer with `CATALLAX_THREADS=1`, a 600-second observation limit, and the rows classified `all_solids_valid_after_builder` in the P1 table. Compare the full records apart from work counters, compare each written STEP SHA-256, and compare the work counters separately.
