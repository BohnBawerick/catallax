## 2026-12-31: a thin form is refused where its file would not open

Pieces: 3 (topology), the feature crate

Change: `form` refuses a form whose own STEP file would not open again, with the code the export gave (`tolerant.trace`, `tolerant.gate`), when it is built. It tries the file of a form whose mean wall, twice its volume over its area, is under a hundred thousandth of the diagonal of its box. A form with walls within its tolerances refuses `numerical.tolerance-pair`, as before.

Why: an admitted form must reopen from its own file.

Work: a thin form is written once more when it is built. A form that was built and then refused at export is now refused when built, so it is no longer drawn or weighed. A wire some millionths of a millimetre thick takes minutes to write.

Migration: none.
