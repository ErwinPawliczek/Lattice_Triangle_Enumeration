# Lattice Triangles with a Prescribed Angle

Computational reproducibility package accompanying the manuscript:

*Lattice triangles with a prescribed angle: explicit asymptotics and a Thomae-type spectrum*

Erwin Pawliczek

## Overview

This repository contains the computational implementations, numerical data, symbolic verification scripts, and figure-generation code accompanying the manuscript.

The manuscript establishes the explicit leading asymptotic coefficient for the enumeration of lattice triangles with a prescribed admissible angle and characterizes its Thomae-type discontinuity.

The computations support the mathematical results but are not substitutes for their proofs.

![Thomae-type spectrum and continuous geometric factor](figures/fig07_spectrum_preview.png)

## Repository contents

- `src/` — Exact enumeration and independent brute-force verification.
- `symbolic/` — Exact rational and algebraic verification of geometric formulas and constants.
- `data/` — Numerical datasets used in the manuscript, with provenance in `data/README.md`.
- `figures/` — Publication-quality figure outputs.
- `scripts/` — Reproduction and plotting utilities.
- `tests/` — Lightweight regression checks.
- `manuscript/` — Notes about manuscript distribution.

## Figures

`figures/` contains the eight paper figures. Figure 3 is provided as two vector panels (`fig03a_arithmetic_mod2.pdf` and `fig03b_arithmetic_N0_25.pdf`) because the parity and N0=25 illustrations have different aspect ratios. Figure 7’s PNG preview is shown above. The algorithm-specific cone figure is excluded.

## Requirements

See [REPRODUCIBILITY.md](REPRODUCIBILITY.md) for software dependencies, build instructions, execution commands, and expected outputs.

## Computational verification

The numerical enumeration dataset contains 40 exact occurrence counts across five prescribed angles, with grid sizes ranging from 16 to 2048. The counting implementation is cross-checked against independent unordered-triple brute-force enumeration in 35 small-grid comparisons. The manuscript’s additional experiments are not inferred from this finite dataset.

## Citation

Please cite the accompanying manuscript and the corresponding archived release of this repository when using these materials. A version-specific DOI will be added after a release is archived. Citation metadata is in [CITATION.cff](CITATION.cff).

## License

Source code is released under MIT; original numerical data and figures are released under CC BY 4.0. See [LICENSE](LICENSE) and [LICENSE-DATA.md](LICENSE-DATA.md). The manuscript is distributed separately and is not covered by these licenses.

## Contact

For mathematical questions, computational discrepancies, or reproducibility issues, please open a GitHub issue or contact the author.
