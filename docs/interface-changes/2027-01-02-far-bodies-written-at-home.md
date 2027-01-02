## 2027-01-02: a body far from the origin is written near it and moved out

Pieces: catallax-step, catallax-import

Change: `catallax_step::move_measured_step(file, by)` is new: a file of `write_measured_step` with its points in space moved. `write_opened` of a body farther from the origin than binary64 can work at writes and judges it from the copy brought home, then moves the file out.

Why: on the far numbers the paths in a surface's parameters were fitted to noise, the files grew many times over, and some bodies were refused or written wrong.

Migration: none.
