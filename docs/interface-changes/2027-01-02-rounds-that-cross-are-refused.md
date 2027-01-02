## 2027-01-02: rounds that would cross are refused

Pieces: catallax-features (steps), every caller that builds a recipe

Change: a round past the radius where the rounds of two edges meet on a face is refused with the exact sentence, which gives that radius. Since every edit goes on within a tolerance, it had been built with the two rounds crossing in a crease. At exactly that radius the rounds only meet, and are built.

Why: a ball of that radius does not fit between the two edges, although each edge alone takes it.

Migration: none for a caller of a release. The refusal carries the cause `fillet.rounds-cross`.
