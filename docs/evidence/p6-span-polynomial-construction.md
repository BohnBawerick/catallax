# Exact B-spline span construction

Adjacent spans in the same U interval reuse the first de Boor pass for the V controls they share. The evaluator keeps one knot window. The second pass, global parameters, homogeneous coefficients and separately budgeted rational extraction are unchanged.

## 00002175

| Measurement | Before | After |
| --- | ---: | ---: |
| Span construction, seconds | 35.87 | 30.42 |
| Span construction, charged work | 205,428 | 120,513 |
| Uncapped opening, seconds | 254.55 | 236.63 |
| Uncapped opening, charged work | 256,898,620 | 256,420,573 |
| Uncapped opening, peak RSS (KiB) | 1,819,396 | 1,827,072 |

The microbenchmark excluded STEP parsing and surface construction. The largest written face in the pinned file had 1,938 spans and degree 5 in both axes. Every ordered coefficient of all four homogeneous polynomials matched byte for byte in the two exact dumps. This observes the written face, not the earlier profile's reported 2,470-span count. The regression also compares the exact coefficients on unit and varying weights with repeated knots, and checks algebraic coefficient definitions when revisiting spans.

The matched uncapped run used native-fit revision `cc39aca57` before and after applying the span evaluator. The earlier main could not reach the hot path because its curve fit refused the body. Both uncapped observers built the same one body with identical opening records apart from work. They used the same release configuration, one worker and `u64::MAX` work, and stopped after writing the opening record. Instruction counters were unavailable on the measurement host.

The saved work is from deadline checkpoints on first-pass blends that no longer run. A cached column does not charge for those blends again. The budgeted rational extractor's charges were not changed, and no existing work assertion needed to be repinned.

## Default allowance

Matched the 822 [frozen P1 controls](../research/step-census-phase-6/README.md) against main `e7cfc6d58` with 20 million work units for opening and the same allowance for export. Body, tier and proof records matched in all 822 cases. The 790 written STEP files matched by SHA-256. No new refusal and no work increase over 10%.

Only `00005387` changed work: native admission fell from 18,031,565 to 18,031,553 units; total opening fell from 19,232,188 to 19,232,176. The 12-unit reduction is from skipped first-pass checkpoints. Export work was unchanged.

## Rerun

Verify the STEP bytes against the [frozen source hashes](../research/step-census/source-hashes.json). Build `catallax-import`'s `span_polynomials` example in release mode. Run it on the same source before and after; pass `--coefficients` in a separate run to compare the ordered exact coefficients without timing serialization. For the capped comparison, use the unmodified `opened_import` observer with `CATALLAX_THREADS=1`, a 600-second observation limit, and the rows classified `all_solids_valid_after_builder` in the P1 table. Compare the full records apart from work counters, compare each written STEP SHA-256, and compare the work counters separately.
