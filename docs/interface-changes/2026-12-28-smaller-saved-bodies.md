## 2026-12-28: saved bodies in format version 7

Pieces: body handover (`catallax_app::handover`), numbers (`catallax_numbers`), shapes (`catallax_shapes`), names (`catallax_recipe`)

Change: `write_body` and `write_numerical` write format version 7. `read_body` and `read_numerical` read that version and no other. The readers of versions 1 to 6 are gone, with the layouts of numerical bodies and their history before the present one, the step that gave such bodies their tolerances back, `Reader::version` and the `since` mark of derived codecs. Every handle, name, fact, check and exact value is kept as before.

- **Equal definitions are written once.** A number, a list of numbers or a face's name that the body holds many times is one record, and each place refers to it. They are one object when read back. A shared value that can still change is never merged. A type opts in with `Codec::VALUE`, or with `#[transfer(value)]` where the codec is derived.
- **Counts, positions, references and variant numbers are short.** They take seven bits to a byte, lowest first, instead of four or eight bytes. Each has one encoding, and any other is refused.
- **Records stand in order.** A record's place is its number, so the number is no longer written.
- **What follows from the record is not written.** A spline writes its controls and weights. Its derivative tables are made when they are first needed, as they are for a spline just built, and so are its weighted controls where they are the plain products. The fact book writes its facts and classes, and rebuilds its lookups.
- **Work is charged by the word.** Copying or hashing eight bytes costs one unit. Before, each byte was charged about seven times.

Why: a gear of 200 teeth took more than 400 million units to save, 20 times the allowance. Saving proved nothing again. It wrote six tables for each spline wall and the same numbers again for each like wall, and it charged the price of an exact step for each byte.

Migration: none for callers of `handover`. Bytes of any other version answer `handover.version-mismatch`; a part is saved and opened again by the same version. `numerical::tolerance::largest_recorded` is gone, and `ToleranceReport::largest_mm` gives that value. An application that compares stored bytes, or that pins the work of a handover, will see both change.
