# P1 raw builder: periodic cuts

The comparison uses the P1 observer and raw checker 2 on the same 16 selected failures at `2ae00bd240e58b5ff43934f2e36de788c534b882` and `efd7f9f8476223afc2e89e72384654e1f6d5d85f`. It measures the emitted STEP bytes, not the number of `PCURVE` entities. Each observation used one kernel thread, `u64::MAX` work, a 600-second deadline and a 6,144 MiB limit. These cases test specific failure modes, not the distribution of the [published P1 census](v0.7.0-p1.csv).

All 16 opened fully and exported on both revisions. Two gained checked solids: `00006470` and `00007330`. None lost one. The other changed files (`00000580`, `00001810`, `00001999`, `00007819`, `00008888`) still failed the raw builder check. Default transfer continued to pass on `00001999` and `00008888`.

| Model | Export work before | Export work after |
|---|---:|---:|
| 00000580 | 2706143 | 12735802 |
| 00001810 | 28336978 | 34681460 |
| 00001999 | 6470007 | 9886696 |
| 00006470 | 493393 | 739211 |
| 00007330 | 224830 | 224794 |
| 00007819 | 2158633 | 2167000 |
| 00008888 | 232196302 | 251354177 |

Exports of `00000421`, `00002730`, `00004445`, `00005106`, `00005168`, `00005169`, `00005800`, `00006037` and `00008575` were byte-identical. Only `00005169` used more export work (204260 to 204286).

`00000580` illustrates the limit of the cut: OpenCASCADE read closed wires on 15 conical and 17 cylindrical faces with seams, but found jumps on other faces. The model still counts as a failure.
