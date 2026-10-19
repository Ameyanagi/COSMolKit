# ReShiki branch of COSMolKit

This branch is upstream [COSMolKit v0.5.0](https://github.com/cosmol-studio/COSMolKit/releases/tag/v0.5.0) (`3cb27d5`) with one change, used by [ReShiki](https://github.com/Ameyanagi/ReShiki) as a Cargo git dependency.

## Changes from v0.5.0

- `.gitmodules`: `update = none` on every `third_party` submodule (RDKit, gemmi, RingDecomposerLib, InChI, musl). These sources are only needed for COSMolKit's own parity tooling. Without this, Cargo clones all of them recursively whenever it resolves a git dependency on this repository.

The four patches on the previous ReShiki branch (`feat/interactive-forcefield-api`, based on v0.3.0) are no longer needed: v0.5.0 includes the InChI hydrogen, cleanup-order, unknown-stereo and string-buffer fixes, an owned interactive force field (`PreparedForceField`), and preserves MMFF aromatic flags on repeated preparation.
