"""Figure 9 (new, v2): content classes beyond parity, (p,q) = (-3,4), omega = -3+4i, N0 = 25.
g(z) = gcd(25, p a - q b) = gcd(25, -3a - 4b) in {1, 5, 25}.
Congruences (checked below):  5 | 3a+4b  <=>  b = 3a (mod 5);   25 | 3a+4b  <=>  b = 18a (mod 25).
Densities (manuscript v2, Lemma 5.4): the share of primitive z lying in L_h tends to 1/psi(h); psi(5) = 6, psi(25) = 30, so
  P(g = 1) = 5/6,  P(g = 5) = 1/6 - 1/30 = 2/15,  P(g = 25) = 1/30,  and  <g> = 5/6 + 5*2/15 + 25/30 = 7/3 = E(25)."""
import math
import csv
from pathlib import Path
from fractions import Fraction
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from figstyle import save, BLUE, ORANGE, VERMILION, TEAL, INK, GREY, DOUBLE
from gtheta import E

p, q = -3, 4
N0 = p * p + q * q
R = 12


def g_formula(a, b):
    return math.gcd(N0, p * a - q * b)


def g_content(a, b):                         # content of omega z, computed directly
    return math.gcd(p * a - q * b, q * a + p * b)


def g_congr(a, b):                           # congruence description
    if (b - 18 * a) % 25 == 0:
        return 25
    if (b - 3 * a) % 5 == 0:
        return 5
    return 1


# ---- validation: three descriptions agree on a large box ----
for a in range(-60, 61):
    for b in range(-60, 61):
        if (a, b) != (0, 0) and math.gcd(a, b) == 1:
            assert g_formula(a, b) == g_content(a, b) == g_congr(a, b), (a, b)
            # Gaussian description (specific to omega = -3+4i = (1+2i)^2): (2+i) | a+bi <=> g >= 5; (3+4i) | a+bi <=> g = 25
            div_2i = (2 * a + b) % 5 == 0 and (2 * b - a) % 5 == 0           # (a+bi)(2-i)/5 integral
            div_34 = (3 * a + 4 * b) % 25 == 0 and (3 * b - 4 * a) % 25 == 0  # (a+bi)(3-4i)/25 integral
            assert div_2i == (g_formula(a, b) >= 5) and div_34 == (g_formula(a, b) == 25), (a, b)
print("checks: gcd(25,-3a-4b) = content of omega z = congruence rule = Gaussian divisibility, all primitive |a|,|b| <= 60")

# densities from 1/psi(h) and the mean E(25)
dens = {1: Fraction(5, 6), 5: Fraction(2, 15), 25: Fraction(1, 30)}
assert sum(dens.values()) == 1 and sum(h * d for h, d in dens.items()) == Fraction(7, 3)
assert abs(E(N0) - 7 / 3) < 1e-14

# empirical class shares in discs |z| <= X (finite samples; the limits are the densities above)
Xs = [10, 30, 100, 300, 1000]
Xmax = Xs[-1]
a = np.arange(-Xmax, Xmax + 1, dtype=np.int64)
A, B = np.meshgrid(a, a, indexing="ij")
r2 = A * A + B * B
G = np.gcd(A, B)
prim = (G == 1) & (r2 > 0)
gv = np.gcd(np.int64(N0), np.abs(p * A - q * B))
shares = {h: [] for h in (1, 5, 25)}
means = []
for X in Xs:
    m = prim & (r2 <= X * X)
    tot = m.sum()
    for h in (1, 5, 25):
        shares[h].append((m & (gv == h)).sum() / tot)
    means.append(gv[m].mean())
# Preserve the finite disc tallies as a reference CSV (exact integer counts,
# empirical proportions, and exact limiting densities).
root = Path(__file__).resolve().parents[2]
with (root / "data/arithmetic_N25_counts.csv").open("w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["region", "radius_or_box", "class_g", "count", "primitive_total", "observed_proportion", "limiting_proportion"])
    for X in Xs:
        m = prim & (r2 <= X * X)
        total = int(m.sum())
        for h, density in zip((1, 5, 25), ("5/6", "2/15", "1/30")):
            count = int((m & (gv == h)).sum())
            w.writerow(["disc", X, h, count, total, f"{count/total:.12g}", density])
print("shares at X = 1000:", {h: round(shares[h][-1], 5) for h in shares}, "mean g:", round(means[-1], 5))
assert abs(means[-1] - 7 / 3) < 0.01 and all(abs(shares[h][-1] - float(dens[h])) < 0.005 for h in dens)

# ---- drawing ----
fig, (axA, axB) = plt.subplots(1, 2, figsize=(DOUBLE, 3.7), gridspec_kw={"width_ratios": [1.15, 1]})
style = {1: dict(marker="o", s=10, color=BLUE),
         5: dict(marker="D", s=26, facecolors="white", edgecolors=ORANGE, linewidths=1.1),
         25: dict(marker="*", s=95, color=VERMILION, linewidths=0)}
pts = [(x, y) for x in range(-R, R + 1) for y in range(-R, R + 1) if (x, y) != (0, 0) and math.gcd(x, y) == 1]
axA.set_axisbelow(True)
axA.grid(True)
for h in (1, 5, 25):
    P = [z for z in pts if g_formula(*z) == h]
    axA.scatter(*zip(*P), zorder=3 + (h > 1), **style[h])
    print(f"   box |a|,|b| <= {R}: g = {h}: {len(P)} points (finite box)")
axA.plot(0, 0, "+", color=INK, ms=6, mew=0.8)
axA.set_xlim(-R - 0.8, R + 0.8)
axA.set_ylim(-R - 0.8, R + 0.8)
axA.set_aspect("equal")
axA.set_xticks(range(-12, 13, 4))
axA.set_yticks(range(-12, 13, 4))
axA.tick_params(length=2)
axA.set_xlabel(r"$a$")
axA.set_ylabel(r"$b$")
axA.set_title(r"$\mathbf{A}$   $\omega=-3+4i$: $g(z)=\gcd(25,\,-3a-4b)$", loc="left")
handles = [Line2D([], [], ls="", marker="o", ms=4, color=BLUE, label=r"$g=1$: all other primitive $z$"),
           Line2D([], [], ls="", marker="D", ms=5, mfc="white", mec=ORANGE, mew=1.1,
                  label=r"$g=5$: $b\equiv3a$ (mod 5), not $g=25$"),
           Line2D([], [], ls="", marker="*", ms=10, color=VERMILION, label=r"$g=25$: $b\equiv18a$ (mod 25)")]
fig.legend(handles=handles, loc="lower center", ncol=3, fontsize=8.5, frameon=False, bbox_to_anchor=(0.5, -0.04),
           handletextpad=0.2, columnspacing=1.2)

# Panel B: shares and mean in growing discs vs the limits from 1/psi(h)
cols = {1: BLUE, 5: ORANGE, 25: VERMILION}
mk = {1: "o", 5: "D", 25: "*"}
for h in (1, 5, 25):
    axB.loglog(Xs, shares[h], mk[h], color=cols[h], ms=6 if h != 25 else 9, zorder=3)
    axB.hlines(float(dens[h]), 7, 4.2e3, color=cols[h], lw=0.8, ls=(0, (4, 2)))
lab = {1: r"$\frac{5}{6}=1-\frac{1}{\psi(5)}$", 5: r"$\frac{2}{15}=\frac{1}{\psi(5)}-\frac{1}{\psi(25)}$",
       25: r"$\frac{1}{30}=\frac{1}{\psi(25)}$"}
for h in (1, 5, 25):
    axB.text(5.5e3, float(dens[h]), lab[h], color=cols[h], fontsize=9.5, ha="left", va="center")
axB.set_ylim(0.02, 1.3)
axB.set_xlim(7, 1.5e6)
axB.set_xticks([10, 100, 1000])
axB.minorticks_off()
axB.set_xlabel(r"disc radius $X$ (primitive $z$ with $|z|\leq X$)")
axB.set_ylabel("share of each class")
axB.set_title(r"$\mathbf{B}$   shares $\to$ densities; mean of $g\to E(25)=\frac{7}{3}$", loc="left")
txt = "mean of $g$:  " + ",  ".join(f"{m:.3f}" for m in means[::2]) + r"  ($X=10,100,1000$)"
axB.text(0.03, 0.66, f"mean of $g$ at $X=10, 100, 1000$:\n{means[0]:.3f},  {means[2]:.3f},  {means[4]:.3f}"
         r"   (limit $\frac{7}{3}=2.333$)", transform=axB.transAxes, fontsize=8.5, va="top")
axB.set_axisbelow(True)
axB.grid(True)
axB.tick_params(length=2)
fig.tight_layout(w_pad=2.0, rect=(0, 0.06, 1, 1))
save(fig, "fig9_classes_25")
