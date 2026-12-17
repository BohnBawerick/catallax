# Catallax

Catallax is an MIT-licensed geometry kernel in safe Rust for [SolidDraft CAD](https://github.com/BohnBawerick/soliddraft). One recipe describes a part. The boundary representation builds its faces and edges; the signed distance field evaluates the same definitions and builds field-only features such as lattices and gyroids.

This is alpha software. See [capabilities and release evidence](docs/CAPABILITIES.md) for what builds, imports and exports today. Valid cases can still refuse.

## STEP exports

On the 2,656 reference files both writers exported, OpenCASCADE's normal read accepted **2,655 Catallax exports (99.96%)** and **2,639 OpenCASCADE self-exports (99.36%)**.

| Frozen P1 reference set | Catallax | OpenCASCADE self-export |
| --- | ---: | ---: |
| Normal read, missing exports count against the writer | 2,655/2,706 (98.12%) | 2,688/2,706 (99.33%) |
| Strict raw stress check | 846/2,706 (31.26%) | 830/2,706 (30.67%) |

[Run and limits](docs/CAPABILITIES.md#step-exports) at `e554b7f`: 50 of Catallax's 51 misses were missing exports, one a reader failure. A normal read does not prove every boundary survived. The [published census](docs/evidence/native-step-periodic-traces.md#p1-census) at `c26b3f9` recorded 2,730/3,000 Catallax solid admissions and supplied the 846 raw passes, not remeasured here.

## Download or build

Get the command-line tools for Linux, macOS or Windows from [GitHub Releases](https://github.com/BohnBawerick/catallax/releases). See [platform requirements and download verification](docs/RELEASING.md#downloads). Catallax does not publish crates to crates.io.

From the repository root, with a Rust toolchain that supports edition 2024:

```sh
cargo build --release -p catallax-cli --bins
target/release/catallax about
```

On Windows, use `target/release/catallax.exe about`. For the application, see [SolidDraft releases](https://github.com/BohnBawerick/soliddraft/releases).

## Documentation

- [Roadmap](ROADMAP.md) and [glossary](docs/GLOSSARY.md) for the joint release plan and terms.
- [Architecture](docs/ARCHITECTURE.md) and [product scope](docs/PRD.md) for where changes belong and what a result must prove.
- [Building and contributing](docs/BUILDING.md), [recipe format](docs/RECIPE.md) and [verification exchange](docs/VERIFY-INTERFACE.md).
- [Code provenance](docs/PROVENANCE.md) and [third-party notices](docs/THIRD-PARTY.md).

[MIT licence](LICENSE). You can copy, change, sell or reuse the code with the licence notice intact.
