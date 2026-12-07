# Phase 6 STEP census baseline

Catallax recorded checked solid exports for **822 of 3,000** frozen STEP files. OpenCASCADE healed **2,706** files to valid solids, including all 822 Catallax passes.

**Proposed D1 target, pending owner confirmation:** checked solid exports on at least **2,030 of those 2,706 files**, rounded up from 75%, while preserving all 822 checked exports in this baseline. That is 1,208 more files in the OpenCASCADE cohort.

[Per-file results](results.csv) give the public model ID, source hash, elapsed time, work where available, outcomes and first blockers for both kernels. The CSV SHA-256 is `d2b30ad0cf3ca3bd97fb32ced950a2fdea89bb946fd7a1267b0ec407b781a20a`.

## Protocol

- **Inputs:** The 3,000 ABC chunk 0000 STEP files in the [frozen source-hash manifest](../step-census/source-hashes.json). The archive SHA-256 is `52e6dd1b6fa38e3cd99af59b662370829129540030975919c3e256dce6ad1dbe`. The original selection SHA-256 and every source hash were verified. [Source and licence scope](../../archive/milestones/R8-public-step-census.md#source-and-licence-scope).
- **Catallax:** Main at `7a86b7ccac26b0c7a116451ec05747c9a5dd89cd`, release build with Rust 1.99.1. Phase 6 used `u64::MAX` for opening and aggregate export so the observer could count work without a practical request cap. The 600-second deadline per file covered opening, export and independent checking. The run kept `CATALLAX_THREADS=1` and the kit's 6,144 MiB per-process RSS guard.
- **OpenCASCADE:** 8.0.1 (OCP 8.0.1.1), in a fresh process per file with a separate 600-second deadline and no work limit. The probe uses default STEP root transfer, default `ShapeFix_Shape` and `BRepCheck_Analyzer`. It does not expose a comparable work counter.
- **Timing:** Both kernels ran on the same shared Linux x86-64 build station. The times describe this paired census, not isolated kernel speed. Both kernels in a pair ran under the same setup.

### Rerun procedure

The census used scratch copies of the Phase 5 tools and a temporary Python 3.12 shard driver with OCP 8.0.1.1. It built the release observer directly and called the per-file entry points.

1. Export `7a86b7ccac26b0c7a116451ec05747c9a5dd89cd` with `git archive` and unpack it into a scratch tree. In the scratch [observer](../../../crates/catallax-import/examples/opened_import.rs), replace `DEFAULT_WORK` with `u64::MAX` in both `with_operation_budget` calls and all three `work_limit` fields. The export allowance covers the whole-document export or all individual body exports together. Set the scratch [collector](../../../tools/research/opened_import_census.py)'s module-level `WORK` to `(1 << 64) - 1`. In `observe`, set the producer timeout to 600 seconds and the independent check's remaining budget to `600 - (time.monotonic() - start)`. Build on the shared station through the Catallax offload lane and use the resulting release `opened_import` example binary.

   ```sh
   cargo +1.99.1 build --manifest-path "$scratch_tree/Cargo.toml" --locked --release -p catallax-import --example opened_import
   ```

2. Recover the original selection from the pinned archive. Match STEP members by the eight-digit model ID at the start of each member's basename. Require exactly one member per ID in the frozen source-hash manifest and verify each extracted file against its SHA-256. Sort the `(model ID, original member name)` pairs by ID and serialize the list with `json.dumps(pairs, indent=2, sort_keys=True) + '\n'`. The selection SHA-256 is `1b11410b220d5e8a3156794f6c8f9cc09091a43dcac9af801215fb3a38d571a5`. Set `csv.field_size_limit(64 * 1024 * 1024)` before reading the [periodic census rows](../step-census-periodic/results.csv) with `csv.DictReader`. Index the rows by model ID and verify their IDs and source hashes against the same manifest.
3. For each pair, call `opened_import_census.observe(binary, source, prior_row, fresh_folder, False)` with the matched periodic row and a fresh capture folder. This supplies the work counts, source coverage and export validity. Then run `occt_census.py probe SOURCE OUTPUT` in a fresh Python subprocess with a 600-second parent timeout. If the parent deadline expires, set the outcome to `timeout` and use the last stage written by the [reference probe](../../../tools/research/occt_census.py) for the blocker, as in `timeout:check_healed`. Measure each kernel's wall time with `time.monotonic()` before and after the call, including timeout handling. Leave unavailable work counts blank and recheck the source hash after both kernels finish.
4. The first 60 pairs in sorted model-ID order ran with four observers and their records were retained. Split the remaining sorted IDs across four slots by taking `remaining[slot::4]` for slot indices 0 through 3. Within each slot, use four workers on disjoint shards of up to five pairs. Save one row atomically per completed pair outside the checkout. On resumption, skip recorded pairs. Publish only after the merged rows contain exactly the 3,000 unique model IDs and source hashes from the manifest. Publish IDs and hashes without archive member names.

A Catallax pass requires complete-source solid admission and an occurrence-preserving STEP export whose solids all pass the kit's independent OpenCASCADE builder check. A partial result or a surface body is not a pass. Builder processing may heal; this is not proof of raw source validity or exact geometric fidelity. An OpenCASCADE pass requires a valid healed shape, all solids valid and no free non-solid topology. Its classifications describe the transferred result, not complete source coverage.

## Outcomes

| Catallax opening outcome | Files |
| --- | ---: |
| Complete-source solids | 2,475 |
| Partial | 266 |
| Retained surfaces | 147 |
| Opening timeout | 104 |
| Opening RSS guard | 7 |
| Refused | 1 |

| Catallax export and independent check | Files |
| --- | ---: |
| All solids checked valid | 822 |
| Invalid after builder processing | 1,884 |
| Retained source surfaces without a checked B-rep | 147 |
| Valid exported subset | 28 |
| Deadline reached | 107 |
| RSS guard reached | 11 |
| Not opened | 1 |

The export column retains opening timeouts and RSS stops. Of the 107 deadlines, 104 stopped during opening, one during export and two during independent checking. Four of the 11 RSS stops occurred during export.

| OpenCASCADE outcome | Files |
| --- | ---: |
| Healed-valid solids | 2,706 |
| Other transferred result (`opened_other`) | 247 |
| Open shell with zero solids (`open_shell`) | 44 |
| Timeout checking the healed shape | 2 |
| Failure during shape fix | 1 |

`opened_other` covers healed shapes that fall outside both the healed-valid-solid and open-shell categories. A shape with a valid solid and a free face can land here because the free face disqualifies it and the open-shell category requires zero solids.

| Per-file elapsed wall time (seconds) | Catallax plus export check | OpenCASCADE reference |
| --- | ---: | ---: |
| Median | 3.832 | 0.815 |
| 95th percentile | 436.898 | 3.269 |

The 95th percentile uses the nearest rank, the 2,850th value in each sorted timing column. The timings include process overhead and deadline cleanup, so observed wall time can slightly exceed 600 seconds. Blank work fields mean the stage did not return a counter; this occurred for 111 Catallax openings and 117 exports. The older one-minute reference and work-capped Catallax runs are not used for comparison.

## First blockers

There is one blocker per nonqualifying file. For incomplete Catallax openings, use the first recorded refusal when available. For complete openings, use the export or independent-check outcome. A timeout or RSS guard is grouped by the stage it stopped. `unsupported` includes refusals whose detail is not a single public type name. The first-blocker counts differ from the export outcomes because a partial import can encounter a blocker before export.

| Catallax first blocker | Files |
| --- | ---: |
| `invalid_after_builder` | 1,646 |
| `incidence_gap` | 182 |
| `timeout:open` | 104 |
| `unsupported` | 87 |
| `import.numerical-unsupported-family` | 29 |
| `malformed` | 25 |
| `unsupported:OFFSET_SURFACE` | 23 |
| `unsupported:TOROIDAL_SURFACE` | 18 |
| `not_solid` | 13 |
| `unsupported:SURFACE_OF_LINEAR_EXTRUSION` | 12 |
| `unsupported:BREP_WITH_VOIDS` | 8 |
| `out_of_memory:open` | 7 |
| `self_intersecting` | 5 |
| `import.opened-body-inventory` | 5 |
| `self_intersection_not_verified` | 5 |
| `out_of_memory:export` | 4 |
| `timeout:raw_reader` | 2 |
| `unsupported:ELLIPSE` | 2 |
| `timeout:export` | 1 |

The OpenCASCADE outcome table also groups its first blockers. The two nonqualifying transferred results are `open_shell` and `opened_other`. The other blockers are the deadline in the healed-shape check and the shape-fix failure.
