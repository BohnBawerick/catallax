# Native STEP traces on the periods readers use

The writer that this note measures was replaced on 30 December 2026 by the one writer of solids within a tolerance, [write.rs](../../crates/catallax-import/src/tolerant/edit/write.rs). The files and tests named below as its own are gone, and the figures stay as they were measured.

Two P1 census files exported by the native sampled writer failed OpenCASCADE's default transfer although the same transfer reads their sources: `00001999` and `00008888`. Both faults were in how the writer placed pcurves on periodic geometry. The fix is in `admission/step/uv.rs`. The model checks below ran OpenCASCADE 8.0.1 through OCP 8.0.1.1 on exports from main and from this change. Main here is `efc9984de6670a4741bbc822239433a91f26598b`, whose kernel matches `c8a7a4a4224498412b8d2a39db8944cbe1a0bd98`.

## 00001999: a closed rim that missed a whole turn

The four failing faces are cylinder bands whose axis placement lies 500 m along the axis from the part. Each band is bounded by two closed circle edges, and each edge's trace goes once round the cylinder. The writer took both ends of a trace from separately projected samples of the same vertex. They missed one period by 1.8e-8 to 2.5e-8 rad, or 3.6e-8 to 5.1e-8 mm in space. The default transfer's healing then turned each band into two faces of zero height: 91 faces and 270 edges instead of the source's 89 and 272, and an invalid solid.

The writer now ends such a trace exactly one period from its start. It keeps the move only where the surface at the moved end stays within the edge tolerance of the 3D curve. The default transfer of the new export is valid with 89 faces and 272 edges, as for the source.

`00008662` is the cone rim that made closed trims keep their fitted seam anchors in #782. Its default transfer stays valid, and it has the same raw builder faults as on main.

## 00008888: arc knots one period from the reader's range

Two of the 20 exported solids failed the default transfer on 57 edge uses with `InvalidRange`, all on torus faces. A STEP edge has no parameter range, so a reader places each end on the curve from its vertex. For a circle that start lies in [0, 2π), and a start within 1e-9 below 2π moves down one period, to just below 0. OpenCASCADE does this in `ElCLib::AdjustPeriodic`. The writer sampled these arcs from 2π − 3e-13 to 2π − 2.7e-11 and wrote the pcurve knots there, one period from the edge range the reader computed.

The writer now shifts a sampled trace's knots by whole periods onto the reader's branch when the edge's 3D curve is a circle or ellipse. The pcurve itself does not move. All 20 solids now pass the default transfer, with no `InvalidRange` use left.

The export still has five fewer edges and vertices than the source under default transfer: 8,048 against 8,053. Those are the five `certified` bodies. The exact model writes each end circle of a small cylinder as one closed edge where the source has two half circles. This is a property of the exact model, not of the native writer, and is unchanged.

## Tests

- `a_closed_edge_round_a_far_placed_surface_writes_exactly_one_turn` exports the elliptic extrusion fixture with its side surface placed 500 m along its axis. On the old writer its rims miss a turn by 1.8e-10 rad.
- `sampled_knots_start_on_the_readers_branch_of_the_period` pins the knot rule on the starts measured on `00008888`.

## P1 census

The [two-writer comparison at `e554b7f`](../CAPABILITIES.md#step-exports) reports 2,655/2,706 Catallax exports and 2,688/2,706 OpenCASCADE self-exports passing a normal OpenCASCADE read. It reuses this census's 846 strict raw passes alongside 830 for OpenCASCADE. Catallax admitted 2,730/3,000 inputs before export.

[native-step-periodic-traces-p1.csv](native-step-periodic-traces-p1.csv) is the full P1 census at `c26b3f99a2e2967bdbf931243d2948b2ed42bd3b`, taken under the P1 profile parameters with raw checker version 2. It has the same columns as [v0.7.0-p1.csv](v0.7.0-p1.csv), and its SHA-256 is `6eda9bbe3575914aeada30a54114b2d26454f5af5bbe88ee4eb72ef2bf23dbd7`. The final head adds a clippy-only rewrite of the same writer code and this note. On the three models above it writes the same bytes with the same charged work.

| Checked exports | v0.7.0-p1.csv | v0.7.0-p1-checker-2.csv | Head |
| --- | ---: | ---: | ---: |
| All 3,000 files | 841 | 844 | 846 |
| OpenCASCADE healed-valid cohort (2,706) | 841 | 844 | 846 |

Against v0.7.0-p1.csv the gains are `00002690`, `00003045`, `00006301`, `00006487` and `00008611`, and there are no losses. The first three come from checker version 2. Main's own observer, run with the same checker, also passes `00003045` and `00008611` with byte-identical exports, so those two come from changes merged after v0.7.0. `00001999`, `00008888` and `00008662` still fail the strict raw builder check on their other faults.

Two files changed from one failure to another. Neither is a pass in any run:

- `00004485`: export refused at v0.7.0; it reaches the memory guard at the head and on main.
- `00006295`: invalid after the builder at v0.7.0 and on main; a deadline stop in the raw check at the head, twice. Open and export work and the exported bytes match main. Main finished it in 597.6 s of its 600, and the Phase 6 baseline timed it out.

Export work against v0.7.0 has a median ratio of 1.001. It rose by more than 10% on 45 files. Main's observer on the same 45 files gives at most 0.9% less export work than the head, so those rises come from main. On the three models above the head adds 0.2% to 0.6% export work over main. Open work is unchanged.

Main itself was not run on all 3,000 files. A file that main passes, v0.7.0 does not, and this change fails would not show in the table.
