#!/usr/bin/env python3
"""Verify the twenty Appendix A configuration integrals exactly.

The table's interval order and dominance labels are encoded below. On every
interval the spans are affine in k. We integrate rho(M,m) with the manuscript's
antiderivative, then simplify the difference from the corresponding P_j over
Q(A,B,C,D). All identities are symbolic; no floating-point arithmetic is used.
"""
from fractions import Fraction

import sympy as sp

A, B, C, D, k = sp.symbols("A B C D k", positive=True)
SYMS = {"A": A, "B": B, "C": C, "D": D}

# Exact P_j expressions transcribed from Appendix A / Recovered_20_Configuration_Formulas.tex.
P = {
    1: "-(A**2*D**2 + 3*B**2*C**2 - 8*B*C**2*D)/(24*B*C**3*D**2)",
    2: "-(A**2*B**2 - 6*B**2*C**2 + C**2*D**2)/(24*B**3*C**3)",
    3: "-(A**2*D**2 - 8*A*B**2*C + 3*B**2*C**2)/(24*A**2*B**3*C)",
    4: "(8*A**2*B*D - 3*A**2*D**2 - B**2*C**2)/(24*A**3*B**2*D)",
    5: "-(A**2*B**2 - 6*A**2*D**2 + C**2*D**2)/(24*A**3*D**3)",
    6: "-(3*A**2*D**2 - 8*A*C*D**2 + B**2*C**2)/(24*A*C**2*D**3)",
    7: "(8*A*B - 3*A*D - 3*B*C)/(24*A**2*B**2)",
    8: "-(A**2*B**3 - 6*A*B**2*C*D + 4*A*B*C*D**2 - A*C*D**3 - 6*B**3*C**2 + 4*B**2*C**2*D - B*C**2*D**2)/(24*B**3*C**2*(A*D+B*C))",
    9: "(A**4*B**4 - 4*A**4*B**3*D + 6*A**4*B**2*D**2 - 4*A**4*B*D**3 + A**4*D**4 - 4*A**3*B**4*C + 12*A**3*B**3*C*D - 4*A**3*B**2*C*D**2 + A**3*B*C*D**3 + 6*A**2*B**4*C**2 - 4*A**2*B**3*C**2*D - 4*A*B**4*C**3 + A*B**3*C**3*D + B**4*C**4)/(24*A**3*B**3*C*D*(A*D+B*C))",
    10: "-(A**3*B**2 - 6*A**3*D**2 - 6*A**2*B*C*D + 4*A**2*C*D**2 + 4*A*B*C**2*D - A*C**2*D**2 - B*C**3*D)/(24*A**3*D**2*(A*D+B*C))",
    11: "-(A**2*D**2 + A*B*C*D - 4*A*C*D**2 + B**2*C**2 - 4*B*C**2*D)/(24*C**2*D**2*(A*D+B*C))",
    12: "-(3*A*D + 3*B*C - 8*C*D)/(24*C**2*D**2)",
    13: "(A**2*B**2*D - 4*A**2*B*D**2 + 6*A**2*D**3 + A*B**3*C - 4*A*B**2*C*D + 6*A*B*C*D**2 - C**2*D**3)/(24*A**2*D**3*(A*D+B*C))",
    14: "(A**4*D**4 + A**3*B*C*D**3 - 4*A**3*C*D**4 - 4*A**2*B*C**2*D**3 + 6*A**2*C**2*D**4 + A*B**3*C**3*D - 4*A*B**2*C**3*D**2 + 12*A*B*C**3*D**3 - 4*A*C**3*D**4 + B**4*C**4 - 4*B**3*C**4*D + 6*B**2*C**4*D**2 - 4*B*C**4*D**3 + C**4*D**4)/(24*A*B*C**3*D**3*(A*D+B*C))",
    15: "(A**3*B*D + A**2*B**2*C - 4*A**2*B*C*D - 4*A*B**2*C**2 + 6*A*B*C**2*D + 6*B**2*C**3 - C**3*D**2)/(24*B**2*C**3*(A*D+B*C))",
    16: "(4*A**2*B*D - A**2*D**2 + 4*A*B**2*C - A*B*C*D - B**2*C**2)/(24*A**2*B**2*(A*D+B*C))",
    17: "(A**2*B**2 - 4*A**2*B*D + 6*A**2*D**2 - 4*A*C*D**2 + C**2*D**2)/(24*A**2*D**2*(A*D-B*C))",
    18: "-(A**2*B**2 - 4*A*B**2*C + 6*B**2*C**2 - 4*B*C**2*D + C**2*D**2)/(24*B**2*C**2*(A*D-B*C))",
    19: "-(A*D + B*C - 4*C*D)/(24*C**2*D**2)",
    20: "(4*A*B - A*D - B*C)/(24*A**2*B**2)",
}

# Type, strict signs, and the dominance/breakpoint sequence from the manuscript table.
ROWS = {
    1: ("MM", "---", "H|A/B|H|C/D|H"),
    2: ("MM", "-+-", "H|A/B|H|C/B|W|C/D|W"),
    3: ("MM", "++-", "W|A/B|W|C/D|W"),
    4: ("MM", "+++", "W|C/D|W|A/B|W"),
    5: ("MM", "+-+", "W|C/D|W|A/D|H|A/B|H"),
    6: ("MM", "--+", "H|C/D|H|A/B|H"),
    7: ("MS", "+++", "W|A/B|W"),
    8: ("MS", "-+-", "H|A/B|H|C/(B-D)|W"),
    9: ("MS", "++-", "W|(A-C)/D|H|A/B|H|C/(B-D)|W"),
    10: ("MS", "+--", "W|(A-C)/D|H|A/B|H"),
    11: ("MS", "---", "H|A/B|H"),
    12: ("SM", "--+", "H|C/D|H"),
    13: ("SM", "+--", "W|C/D|W|A/(D-B)|H"),
    14: ("SM", "---", "H|(C-A)/B|W|C/D|W|A/(D-B)|H"),
    15: ("SM", "-+-", "H|(C-A)/B|W|C/D|W"),
    16: ("SM", "++-", "W|C/D|W"),
    17: ("SS", "+-", "W|(A-C)/(D-B)|H"),
    18: ("SS", "-+", "H|(A-C)/(D-B)|W"),
    19: ("SS", "--", "H"),
    20: ("SS", "++", "W"),
}

BOUNDARIES = {
    "A/B": A / B, "C/D": C / D, "C/B": C / B, "A/D": A / D,
    "C/(B-D)": C / (B - D), "(A-C)/D": (A - C) / D,
    "A/(D-B)": A / (D - B), "(C-A)/B": (C - A) / B,
    "(A-C)/(D-B)": (A - C) / (D - B),
}

VALUES = sorted({sp.Rational(i, j) for j in range(1, 7) for i in range(1, 13)})


def sign(value):
    return "+" if value > 0 else "-" if value < 0 else "0"


def sample_for(kind, signs):
    third = {"MM": "L", "MS": "Q", "SM": "R", "SS": None}[kind]
    for b in VALUES:
        for c in VALUES:
            for d in VALUES:
                v = [1 - c, b - d]
                if third == "L":
                    v.append(d - b * c)
                elif third == "Q":
                    v.append(b - b * c - d)
                elif third == "R":
                    v.append(c * d - d - b * c)
                if "".join(map(sign, v)) == signs:
                    return {A: sp.Integer(1), B: b, C: c, D: d}
    raise AssertionError(f"no rational sample for {kind} {signs}")


def boundary_value(token, sample):
    return sp.cancel(BOUNDARIES[token].subs(sample))


def affine_for(kind, base, slope, left, right, sample):
    """Select the active exact linear branch on one open interval."""
    xlo = sp.Rational(left)
    xhi = sp.oo if right is sp.oo else sp.Rational(right)
    x = xlo + 1 if xhi is sp.oo else (xlo + xhi) / 2
    if kind == "S":
        return base + slope * k
    if sp.Rational(slope.subs(sample) * x) < sp.Rational(base.subs(sample)):
        return base
    return slope * k


def primitive(M, m):
    M0 = sp.expand(M).coeff(k, 0)
    M1 = sp.expand(M).coeff(k, 1)
    m0 = sp.expand(m).coeff(k, 0)
    m1 = sp.expand(m).coeff(k, 1)
    if sp.simplify(M1) == 0:
        return ((2 * M0 - m0) * k - m1 * k**2 / 2) / (12 * M0**3)
    return -(2 - m1 / M1) / (12 * M1 * M) + (m0 - m1 * M0 / M1) / (24 * M1 * M**2)


def exact_row_integral(index, kind, sequence, sample):
    pieces = sequence.split("|")
    dominant = pieces[0::2]
    boundaries = pieces[1::2]
    numeric_bounds = [boundary_value(b, sample) for b in boundaries]
    assert all(x > 0 for x in numeric_bounds), (index, numeric_bounds)
    assert numeric_bounds == sorted(numeric_bounds), (index, numeric_bounds)
    endpoints = [sp.Integer(0), *[BOUNDARIES[b] for b in boundaries], sp.oo]

    wkind, hkind = kind
    w_exprs, h_exprs = [], []
    for lo, hi in zip([sp.Integer(0), *numeric_bounds], [*numeric_bounds, sp.oo]):
        w_exprs.append(affine_for(wkind, A, B, lo, hi, sample))
        h_exprs.append(affine_for(hkind, C, D, lo, hi, sample))

    total = sp.Integer(0)
    for j, label in enumerate(dominant):
        w, h = w_exprs[j], h_exprs[j]
        M, m = (w, h) if label == "W" else (h, w)
        F = primitive(M, m)
        left, right = endpoints[j], endpoints[j + 1]
        upper = sp.Integer(0) if right is sp.oo else F.subs(k, right)
        lower = F.subs(k, left)
        total += upper - lower
    return sp.cancel(total)


def main():
    rho = (2 * (sp.Symbol("M0") + sp.Symbol("M1") * k) - (sp.Symbol("m0") + sp.Symbol("m1") * k)) / (12 * (sp.Symbol("M0") + sp.Symbol("M1") * k) ** 3)
    M0, M1, m0, m1 = sp.symbols("M0 M1 m0 m1")
    F = -(2 - m1 / M1) / (12 * M1 * (M0 + M1 * k)) + (m0 - m1 * M0 / M1) / (24 * M1 * (M0 + M1 * k) ** 2)
    assert sp.cancel(sp.diff(F, k) - rho) == 0

    for index in range(1, 21):
        kind, signs, sequence = ROWS[index]
        sample = sample_for(kind, signs)
        derived = exact_row_integral(index, kind, sequence, sample)
        stated = sp.sympify(P[index], locals=SYMS)
        discrepancy = sp.cancel(derived - stated)
        assert discrepancy == 0, f"P_{index} exact symbolic discrepancy: {discrepancy}"
    print("Verified all 20 P_j formulas as exact rational identities using SymPy.")


if __name__ == "__main__":
    main()
