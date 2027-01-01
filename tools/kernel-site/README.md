# Kernel site comparison tools

The fixed cases, runners and one-command release rerun behind
`site/compare.html` and `docs/evidence/v0.9.0-comparison.md`.

## Files

| File | Role |
|---|---|
| `cases.py` | Fixed capability cases (13 lines, 65 cases), truths, tolerances, ten ordinary jobs and the 20-step edit part. Declared before a run. |
| `catallax_adapter.py` | Translates a fixed case to a Catallax recipe and calls `catallax-verify`, `site_probe` or `guard_probe`. |
| `occt_runner.py` | Runs the same case with the pinned OpenCASCADE Python bindings (`cadquery-ocp==8.0.1.2.0`). |
| `solidcraft_runner.py` | Runs the same case with the published SolidCraft CLI and its command scripts. |
| `checker.py` | Outside checks: reads exported STEP/IGES with OpenCASCADE and compares volume, section lengths and drawn outlines against the filled mesh with the case formula or stored reference. |
| `measure.py` | Main driver: capability cases, ten ordinary jobs (three measured runs after one warm-up job per kernel), and opening 300 public STEP files under the same 30 s limit. Pins one core with `taskset` when `--core` is given. |
| `open-files.json` | Public selection of 300 P1 census STEP files (every tenth file sorted by size, pinned by size and SHA-256); download or collect from `tools/guard/list` inputs. |

| `select_public.py` | Selects the 20 fixed public picks per operation before any kernel run; applies the independent proof corrections. |
| `proofs.py` | Pure-Python STEP reads and rational B-spline quadrature that prove the corrected cases (wall and round refusals, two-skin hollowing, spline volume) and write the proofs beside the picks. |
| `soliddraft_steps.py` | Drives SolidDraft v0.11.2 over its local MCP server under `xvfb-run` and times whole person steps. Not part of the kernel bars. |
| `run_release.py` | One command for the release-tag rerun: measure, time SolidDraft, import/render the site and check it. |

Run `measure.py --help` and `soliddraft_steps.py --help` for their options.
Refresh the independent proofs beside the fixed public picks with:

```sh
python3 tools/kernel-site/proofs.py --open-dir CENSUS300 \
  --picks tools/kernel-site/public-picks.json --write
```

The output of `measure.py` is raw local JSON (paths included); the site
projection and the public raw file are written by
`site/render/compare.py --import-run` and strip local paths.

## Release-tag rerun (one command)

On a checkout of the release tag on the quiet measuring machine, with the
release binaries, OCP Python environment, published SolidCraft and SolidDraft
trees, and the 300 census files in place:

```sh
python3 -B tools/kernel-site/run_release.py --out /tmp/cx-release \
  --core 8 \
  --catallax-verify PATH/catallax-verify \
  --site-probe PATH/examples/site_probe \
  --guard-probe PATH/examples/guard_probe \
  --occt-python PATH/python --occt-runner tools/kernel-site/occt_runner.py \
  --solidcraft-cli PATH/solidcraft-cli \
  --solidcraft-runner tools/kernel-site/solidcraft_runner.py \
  --open-dir PATH/census300 --open-files tools/kernel-site/open-files.json \
  --soliddraft-app PATH/soliddraft-app --soliddraft-lib-dir PATH/lib \
  --label 0.9.0 --revision "$(git rev-parse HEAD)" \
  --measured-on "DATE" --machine "MACHINE DESCRIPTION"
```

This reruns all three measurement modes, times SolidDraft, writes
`site/compare-results.json`, `site/compare.html`, `site/index.html`,
`docs/evidence/v0.9.0-comparison.md` and `docs/evidence/v0.9.0-comparison.json`,
and checks that the page and homepage summary match the committed projection.
For a page-only check after import:

```sh
python3 -B site/render/compare.py --check
```

## Fixed method

- Capability lines have five cases each (six for lofts and sweeps): 65 cases
  total. A case counts only when the kernel answers and an outside check
  fixed with the case passes: a closed-form volume, a stored reference, a
  section length, a drawing outline compared with the filled mesh within
  2 px with no gap and hidden lines present, a weight error interval
  containing the formula, or STEP/IGES re-read by an outside program.
  Public parts are opened within each program's tolerance before every
  operation. A mirror about a flat face may end as one solid or two
  touching solids with twice the input volume. Hollowing accepts one or two
  valid solids where the proof shows the opened face is the only join of two
  skins; where the proof shows a 1 mm wall or round cannot fit, refusal is the
  correct answer and an answer is rejected. OpenCASCADE is the outside
  reader for Catallax and SolidCraft; Catallax is a second outside reader
  for SolidCraft where OpenCASCADE and the formula disagree.
- Ordinary jobs run with one warm-up job per kernel, three measured runs,
  and the same build/export definitions in `measure.py`. Catallax and
  OpenCASCADE rebuild the edited 20-step part; SolidCraft uses its native
  parameter change.
- Opening times use the same 30 s wall limit for every kernel on 300 public
  STEP files. The page reports median and 90th percentile over files opened
  within the limit, with timeouts and failures listed separately; raw data
  keeps whole-process wall time and every record.
- Timings are one machine, one pinned core and no other jobs, not a general
  speed ranking.

## Tools and licences

The runners only launch published programs; no upstream source or code is
copied into this repository. SolidCraft is run as published from its release
archive; OpenCASCADE is used through its published Python bindings
(`cadquery-ocp`); SolidDraft is the published release application. See
`site/THIRD-PARTY.txt` and the evidence note for version pins and checksums.
