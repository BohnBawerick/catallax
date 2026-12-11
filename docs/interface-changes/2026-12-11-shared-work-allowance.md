## 2026-12-11: shared work allowance between native bodies

Pieces: catallax-numbers, 8 (STEP import repair)

Change: `catallax_numbers::shared_attempt` runs one of several items under a share of the request's work allowance. An item that runs out of its share, or of the whole allowance, gives its charges back and leaves the request not exhausted. `catallax_numbers::operation_work_left` returns what the allowance has left. Native admission uses them to share the request's allowance between the bodies of each round.

Why: ROADMAP 6.1, fair sharing of the native admission allowance between bodies. A body that ran until the allowance was spent ended every later body with `request_limit`.

Migration: none for callers. In a file of several native bodies, a later body that `request_limit` refused before can now be admitted, and a body refused for want of work reports `resource_limited` at the stage it reached. Work given back stays on the record in `OperationWork::refunded`, so `OperationWork::used` can be lower than before for a file whose bodies ran out.
