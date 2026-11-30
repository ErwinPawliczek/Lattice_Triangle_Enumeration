# Reproducing the computational results

## Software

The package uses a C++17 compiler, GNU Make, Python 3, and the pinned Python dependencies in `requirements.txt` (NumPy, SciPy, Matplotlib, SymPy, and mpmath). On a fresh machine:

```sh
git clone https://github.com/ErwinPawliczek/Lattice_Triangle_Enumeration.git
cd Lattice_Triangle_Enumeration
python3 -m venv .venv
. .venv/bin/activate
python -m pip install --upgrade pip
python -m pip install -r requirements.txt
make reproduce
```

`make reproduce` builds the exact counter, regenerates the count CSV and exact annular tables, runs its independent small-grid oracle, verifies exact symbolic identities, generates the figures and validates the reference data and outputs. `make annuli` separately reruns the four large annular calculations (n=4000,8000 for two angles); this is the most time-intensive stage. Individual entry points are `make build`, `make test`, `make counts`, `make annuli`, `make symbolic`, `make figures`, `make verify`, and `make clean`.

## Expected outputs

- `data/exact_counts.csv`: 40 exact counts for five reduced angle pairs and `n=16,32,...,2048`.
- `make test`: 35 comparisons between the master-identity enumerator and direct unordered triples of grid points.
- `symbolic/verify_configurations.py`: exact rational-function checks of all twenty configuration formulas.
- `symbolic/verify_closed_forms.py`: exact partial-fraction, integral, named-constant, and Euler-factor checks.
- `symbolic/verify_exceptional_arc.py`: exact discriminant and sample-root checks. It does not independently reprove the Baker logarithm argument.
- `make figures`: publication figures, including Figure 7’s finite spectrum sample with the geometric factor and Figure 8’s exact-count comparison.

The normalized-count panel plots `occurrences/(n^4 ln n)` and the theoretical coefficient. The second panel plots the relative discrepancies of the doubling estimator at the finite base sizes available in the dataset. This is finite numerical evidence, not a claim of a proved convergence rate.

## Data provenance and precision

The occurrence dataset was newly computed by direct evaluation of the master identity and is not recovered older large-scale data. The C++ implementation has a distinct brute-force oracle which tests all unordered triples on small grids; it passes 35 comparisons (five angles, `n=2,...,8`). The numerical experiments reported here are restricted to the reproducible dataset with grid sizes up to `n=2048`.

See `data/README.md` for field-level schemas and each table’s provenance. Exact counts, Gaussian norms, rational factors, and symbolic identities use integer/rational arithmetic. Integrals and displayed coefficients use floating-point quadrature. The spectrum uses a coordinate cutoff `|p|<=12`, `1<=q<=12`; it is not an exhaustive height cutoff. Tensor Gauss–Legendre orders, adaptive-quadrature comparisons, and finite tolerances are recorded in the source and CSVs. The annular illustration uses exact integer inputs at `n=4000,8000`, with finite checks documented in `scripts/annuli/fig8_log_annuli.py`; its guide curves describe an intermediate range only.

The source figure scripts write PDF and PNG assets and selected CSV diagnostics. No machine-specific paths are required.
