# P1 raw builder: face copies and poles

The [periodic cut sample](p1-periodic-cuts.md) was rerun at `d138e2aac5ea16ff3c035831d8dd9f08f095fb7b` against `2ae00bd240e58b5ff43934f2e36de788c534b882` with the same P1 limits and checker 2. All 16 opened fully and exported. The raw check gained `00002730`, `00004445` and `00005106` in addition to `00006470` and `00007330`. No model in this sample lost a checked solid. This is a diagnostic sample, not a census estimate.

Default transfer still accepted `00001999` and `00008888`. Both still failed the raw check. `00000421`, `00000580`, `00001810`, `00005168`, `00005169`, `00005800`, `00006037`, `00007819` and `00008575` also remained raw failures. In particular, the raw reader still returned missing curves on `00005169` despite the written seam pairs. A written association alone does not count as a pass.

All 16 exports changed bytes. Work includes sampling both the 3D edge and the surface to check fitted curves. The largest relative increases were on `00000421` and `00002730`.

| Model | Export work before | Export work after |
|---|---:|---:|
| 00000421 | 1399128 | 47025512 |
| 00000580 | 2706143 | 3751091 |
| 00001810 | 28336978 | 48628773 |
| 00001999 | 6470007 | 8162272 |
| 00002730 | 61934 | 1625039 |
| 00004445 | 16502 | 367015 |
| 00005106 | 1506994 | 1619121 |
| 00005168 | 1330201 | 9557700 |
| 00005169 | 204260 | 227614 |
| 00005800 | 44931320 | 46502339 |
| 00006037 | 3840518 | 6873895 |
| 00006470 | 493393 | 740460 |
| 00007330 | 224830 | 224794 |
| 00007819 | 2158633 | 4643580 |
| 00008575 | 39805977 | 892692017 |
| 00008888 | 232196302 | 601506517 |
