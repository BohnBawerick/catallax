## 2026-12-18: exact import rebuilds rounded edges on curved faces

Pieces: import, SolidDraft

Change: `apply_source`, and so `apply`, `rebuild_source` and recipe import steps, rebuilds rounded edges and vertices on a solid's exact carriers. A straight edge whose written line misses one of its faces becomes the one component of its two faces' carrier intersection within 1 nm of both written ends. Each vertex on it becomes the one point within 1 nm where an incident edge meets another incident face. Every incidence of a rebuilt vertex is then proved exactly. It applies only to straight edges on a curved face and their vertices. A solid the binary-noise cleanup would restore is left to that cleanup. The import record gains nothing. See the [evidence](../evidence/rounded-curved-incidence.md).

Why: A recess floor 7 mm from the axis of a radius 10 bar meets the bar at x = ±√51. The exact writer, like any STEP writer, rounds those points, and the exact reader refused every such file after spending its whole work allowance in the pair check. SolidDraft's 6.14 C recess in cylindrical stock needs these files to reopen exactly.

Migration: none for files that open today. They open as before, and the 822 census controls give identical responses. Files with rounded lines on curved faces now open exactly where they refused. Their rebuilt edges are lines with algebraic origins, and their rebuilt vertices have algebraic coordinates. The tolerant opening, `open_step`, is unchanged.
