## 2027-01-02: a refusal for want of room is the exact one again

Pieces: catallax-features (the evaluator), every reader of a fillet or chamfer refusal

Change: where the exact construction refuses with `fillet.radius-too-large`, `fillet.unsupported-overflow`, `fillet.contact-off-face` or `chamfer.unsupported-overflow` and the construction within a tolerance refuses too, the refusal is the exact one, code and text, with the other as its cause. It had taken the code `chamfer.tolerant-clearance` or `fillet.radius-too-large` and both texts.

Why: an application reads the code and the text to say which face is in the way and what size fits.

Migration: none for a caller that reads the exact codes. What the second construction found is in `Refusal::causes`.
