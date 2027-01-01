# Opening ten public STEP files: where Catallax spends the time

Ten files fixed by byte-size rank in the 300-file public selection: ranks 15, 45, 75, ..., 285 sorted by size then model id. Times are from the committed opening run (same pinned core, 30 s limit). Internal time is the program timer; wall is the whole process.

| Rank | File | Bytes | Catallax internal (ms) | Catallax wall (ms) | SolidCraft internal (ms) | SolidCraft wall (ms) |
|---:|---|---:|---:|---:|---:|---:|
| 15 | `00006348.step` | 11,966 | 11.4 | 14.2 | 3.5 | 61.0 |
| 45 | `00000029.step` | 24,089 | 15.9 | 18.9 | 3.8 | 64.2 |
| 75 | `00001766.step` | 41,163 | 13.0 | 15.9 | 3.8 | 59.0 |
| 105 | `00005237.step` | 65,127 | 19.3 | 22.5 | 4.5 | 66.0 |
| 135 | `00005039.step` | 104,208 | 39.4 | 43.3 | 4.9 | 65.9 |
| 165 | `00000116.step` | 160,239 | 62.5 | 66.8 | 6.7 | 78.3 |
| 195 | `00002611.step` | 267,601 | 85.1 | 90.1 | 7.5 | 72.8 |
| 225 | `00008786.step` | 477,371 | 171.6 | 177.4 | 11.1 | 86.1 |
| 255 | `00005251.step` | 1,048,847 | 364.9 | 373.0 | 20.4 | 104.0 |
| 285 | `00009787.step` | 3,955,108 | 507.9 | 526.9 | 68.7 | 276.3 |

Profile: `perf record -C 8 -e cpu-clock -F 1999 -g` over 5 repeats of those ten opens in `site_probe open --timing-only` (13,648 samples). The report is self-time by symbol; the largest named groups were STEP decode/geometry-source parsing (about 9%), reading/repairing/building bodies (about 13%), exact binary64 proximity bounds in `catallax_shapes` (about 14%), exact rational/interval arithmetic in `catallax_numbers` (about 14%), allocator/standard-library/libm work (about 19%), and exact proof/solid writing (about 3%), with the rest spread over kernel page faults and small helpers. The largest single symbols were `hypot` (4.0%), `malloc` (2.0%), rational `gcd` (1.9%), and `catallax_shapes::binary64::nearest` hold/law and import chart-edit helpers around 1-1.5% each.

Answer: the 37 ms median vs 5 ms internal difference is not process start, not weight or volume, and not a second read of the bytes. The timing-only probe returns before weighing/exporting, reads the file bytes once and passes them to `open_step`, and `perf` attributes the time to Catallax parsing the STEP text into its retained source, checking the hash/schema and inventory, reading and repairing native topology (seams, poles, face/edge fits), evaluating exact rational and binary64 interval proximity/face-bound checks for boundary validity, trying an exact-body upgrade, and writing the solid model. SolidCraft's CLI `file.insert_step` timer reports only that command (it does not include its own process start either); Catallax's process start is only about 2-3 ms over its internal time on these files, while SolidCraft's whole process adds about 55-60 ms of startup, so on whole-process wall time the ten-file median is about 55 ms for Catallax versus 69 ms for SolidCraft. The internal gap is therefore the validation/repair/exact-proof work Catallax does during import, not starting the program, weights, or reading twice.
