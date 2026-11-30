# Symbolic checks

Run `python3 symbolic/verify_configurations.py`, `python3 symbolic/verify_closed_forms.py`, and `python3 symbolic/verify_exceptional_arc.py` (or `make symbolic`). The configuration checker uses exact SymPy rational functions to verify all twenty Appendix A integral identities. The closed-form checker verifies the named partial fractions, exact integrals, and Euler factors. The exceptional-arc checker verifies the quadratic discriminant and the exact roots for `(7,9)` and `(4,5)`. It records but does not independently rederive the manuscript’s Baker logarithm reduction.

These are computational consistency checks, not proofs of the manuscript’s theorems.
