## 2026-12-30: one way to a body of an opened part

Pieces: 8 (STEP import), callers that read an opened or edited part

Change: `OpenedStep::exact(index)` gives the model a body was proved exactly in, and `BodyOutcome::is_loose()` says whether only surfaces could be read of it. A `tolerant::Error` turns into a `Refusal` with `?`. `TolerantEvaluation::views`, `counts` and `edge_names` are gone.

Why: they told three kinds of body apart to say the same of each. `OpenedStep::solid` answers for any of them.

Migration:

```rust
let solid = result.opened().solid(index, dec)?;
let counts = solid.model.counts(solid.body);
let names = solid.edges.iter().map(|(name, _)| name);
```

An exact body has names of its edges there too. `edge_names` gave none.

The model that `solid` gives has no copies of the edges on their faces, but where only a copy tells which part of a surface is meant. Its tolerances are those found when the file was opened. A caller that wants the copies makes them with `TolerantImport::filled`.
