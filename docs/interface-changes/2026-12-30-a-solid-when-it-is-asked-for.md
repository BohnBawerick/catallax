## 2026-12-30: a body of a file becomes a solid of the one model when it is first asked for

Pieces: STEP and IGES exchange (`catallax_import`)

Change: opening a file no longer makes the solid of the one model for each body. The first edit or weight of a body makes it, and it is kept with the opened file. No request is charged for it. This corrects the [one solid model](2026-12-28-one-solid-model.md), where `OpenedStep` made all of them.

Why: a file of thousands of bodies took gigabytes and minutes for solids that nobody had asked for. A request that paid for the solid could run out where the next one, which finds it made, does not.

Migration: none. `native_admission_work_used` is smaller by what the solids took.
