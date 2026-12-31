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

The request that asks for a body first makes it, and pays for that from its own allowance. A request that runs out leaves nothing behind.

`model.counts` counts what the model holds. A round face of an exact body has its seam as an edge there, with a corner at each end, so an exact body counts more edges and corners than it did: a bored block with round bosses has 24 edges and 16 corners, where it had 20 and 8. The faces, shells and bodies are the same. A whole ball counts no corner, where it counted one.
