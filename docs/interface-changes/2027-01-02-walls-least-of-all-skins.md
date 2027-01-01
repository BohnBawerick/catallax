## 2027-01-02: a too-thick refusal names the least figure of all skins

Pieces: catallax-topology (skin move), catallax-import (walls and offsets)

Change: once one skin of a wall or an offset has no room, the other skins are searched, without being built, and the refusal names the smallest figure found, whatever order the faces come in. `SkinOptions` has the field `search_only`, false by default.

Why: the other skins were not looked at, so the figure depended on the order of the faces.

Migration: a `SkinOptions` written without `..Default::default()` takes the new field.
