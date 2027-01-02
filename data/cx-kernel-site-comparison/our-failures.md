# Catallax failures

One line per failing case, with its input file where there is one, and the cause in plain words; these are to be cured before the release.

- `export-cone`: no IGES file was written
- `hard-draft-after-round` (hard shape): draft refused after a round because the rounded faces need a construction it does not have
- `hard-spring-plate` (hard shape): spring union refused a spline wall section it cannot intersect
- `hard-freeform-hole-round` (hard shape): rounding refused a freeform face contact it does not construct
- `pub-section-00003888` (00003888.step): the section cut refused a surface pair it cannot intersect
- `pub-drawing-00003888` (00003888.step): the visible drawing outline has a gap against the filled mesh (55 of 1885 outline pixels uncovered within 2 px)
