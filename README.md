# Catallax

Catallax is an MIT-licensed geometry kernel in safe Rust for [SolidDraft CAD](https://github.com/BohnBawerick/soliddraft). One recipe describes a part. The boundary representation builds its faces and edges; the signed distance field evaluates the same definitions and builds field-only features such as lattices and gyroids.

This is alpha software. See [capabilities and release evidence](docs/CAPABILITIES.md) for what builds, imports and exports today. Valid cases can still refuse.

## STEP exports

In the Catallax 0.8.0 census of the 3,000 P1 files, OpenCASCADE's normal read accepted **2,687 Catallax exports (99.96%)** and **2,671 OpenCASCADE self-exports (99.37%)** on the 2,688 reference files both writers exported.

| Frozen P1 reference set | Catallax 0.8.0 | OpenCASCADE self-export |
| --- | ---: | ---: |
| Normal read, missing exports count against the writer | 2,687/2,706 (99.30%) | 2,687/2,706 (99.30%) |
| Strict raw stress check | 1,128/2,706 (41.69%) | 830/2,706 (30.67%) |

[Run and limits](docs/CAPABILITIES.md#step-exports): of Catallax's 19 misses on the frozen set, 18 produced no export within the 600-second deadline or memory guard, and one export failed the read. A normal read does not prove every boundary survived. Catallax admitted 2,760 of the 3,000 inputs. The OpenCASCADE strict raw figure comes from the [published comparison](docs/evidence/p6-normal-read-parity.md#results).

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
