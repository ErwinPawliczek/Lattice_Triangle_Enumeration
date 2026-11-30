"""Figure 4 (v2: 2x2 panels integer pairs -> Riemann cells n=24 -> n=96 -> continuous weight): admissible leg multipliers (s,t) for one primitive direction, and the rescaled weight.
Example: right angle (p,q) = (0,1), z = (3,2), y(z) = Jz = (-2,3), n = 24.
Legs u = s z, v = t y. Spans from the three vertices 0, u, v:
  W(s,t) = max(0,3s,-2t) - min(0,3s,-2t) = 3s + 2t,   H(s,t) = max(0,2s,3t) - min(0,2s,3t) = max(2s,3t)  (s,t > 0).
Weight B_n(sz,ty) = (n-W)^+(n-H)^+. Rescaled (sigma,tau) = (s,t)/n: w(sigma,tau) = (1-W(sigma,tau))^+(1-H(sigma,tau))^+.
Manuscript (v2) Lemma 4.1(b): |sum_{s,t>=1} B_n(sz,ty) - n^4 P(alpha_z)/(|z||y|)| <= 24 n^3 (1/|z| + 1/|y|), and
int int w d sigma d tau = P(alpha_z)/(|z||y|) by the substitution rho_1 = sigma|z|, rho_2 = tau|y|."""
import math
import random
import numpy as np
import sympy as sp
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon
import os
from figstyle import save, OUT, BLUE, ORANGE, TEAL, VERMILION, INK, GREY, DOUBLE

p, q = 0, 1
z = (3, 2)
n = 24
N0 = p * p + q * q
wz = (p * z[0] - q * z[1], q * z[0] + p * z[1])
g = math.gcd(*wz)
y = (wz[0] // g, wz[1] // g)
assert y == (-2, 3)


def spans(s, t):
    """W, H computed directly from the vertices 0, s z, t y."""
    xs = (0, s * z[0], t * y[0])
    ys = (0, s * z[1], t * y[1])
    return max(xs) - min(xs), max(ys) - min(ys)


def W_lin(s, t):
    return 3 * s + 2 * t


def H_lin(s, t):
    return max(2 * s, 3 * t)


# ---- validation 1: analytic span formulas vs direct vertex spans (integers and random reals) ----
for s in range(1, 40):
    for t in range(1, 40):
        assert spans(s, t) == (W_lin(s, t), H_lin(s, t))
rng = random.Random(1)
for _ in range(20000):
    s, t = rng.uniform(0, 30), rng.uniform(0, 30)
    W, H = spans(s, t)
    assert abs(W - W_lin(s, t)) < 1e-9 and abs(H - H_lin(s, t)) < 1e-9

# integer pairs: admissible (positive weight) and boundary (weight 0, W = n or H = n)
pos = [(s, t) for s in range(1, n) for t in range(1, n) if W_lin(s, t) < n and H_lin(s, t) < n]
bnd = [(s, t) for s in range(1, n) for t in range(1, n)
       if W_lin(s, t) <= n and H_lin(s, t) <= n and (W_lin(s, t) == n or H_lin(s, t) == n)]
for s, t in pos:
    W, H = spans(s, t)
    assert W < n and H < n and (n - W) * (n - H) > 0
for s, t in bnd:
    W, H = spans(s, t)
    assert max(0, n - W) * max(0, n - H) == 0
# nothing outside the plotted window has positive weight
assert all(max(0, n - spans(s, t)[0]) * max(0, n - spans(s, t)[1]) == 0
           for s in range(1, 200) for t in range(1, 200) if (s, t) not in pos)
print(f"checks: spans agree with linear forms; {len(pos)} pairs with positive weight, {len(bnd)} boundary pairs (weight 0)")

# ---- validation 2: exact integral of w, three independent ways ----
S, T = sp.symbols("xi eta", nonnegative=True)
f1 = (1 - 3 * S - 2 * T) * (1 - 2 * S)        # region 2 sigma >= 3 tau
f2 = (1 - 3 * S - 2 * T) * (1 - 3 * T)        # region 3 tau >= 2 sigma
I1 = sp.integrate(sp.integrate(f1, (T, 0, 2 * S / 3)), (S, 0, sp.Rational(3, 13))) + \
     sp.integrate(sp.integrate(f1, (T, 0, (1 - 3 * S) / 2)), (S, sp.Rational(3, 13), sp.Rational(1, 3)))
I2 = sp.integrate(sp.integrate(f2, (S, 0, 3 * T / 2)), (T, 0, sp.Rational(2, 13))) + \
     sp.integrate(sp.integrate(f2, (S, 0, (1 - 2 * T) / 3)), (T, sp.Rational(2, 13), sp.Rational(1, 3)))
I_exact = sp.nsimplify(I1 + I2)
I_float = float(I_exact)
# (b) midpoint rule directly on w
K = 4000
gs = (np.arange(K) + 0.5) / K / 3
GS, GT = np.meshgrid(gs, gs, indexing="ij")
wgrid = np.clip(1 - 3 * GS - 2 * GT, 0, None) * np.clip(1 - np.maximum(2 * GS, 3 * GT), 0, None)
I_mid = wgrid.sum() * (1 / 3 / K) ** 2
# (c) P(alpha_z)/(|z||y|) from the polar formula of gtheta.py (unit legs e^{i alpha}, e^{i(alpha+theta)})
alpha, theta = math.atan2(z[1], z[0]), math.pi / 2
Nb = 200000
be = (np.arange(Nb) + 0.5) * (math.pi / 2 / Nb)
c, s_ = np.cos(be), np.sin(be)
x1, x2 = c * math.cos(alpha), s_ * math.cos(alpha + theta)
y1, y2 = c * math.sin(alpha), s_ * math.sin(alpha + theta)
Wp = np.maximum(np.maximum(x1, x2), 0) - np.minimum(np.minimum(x1, x2), 0)
Hp = np.maximum(np.maximum(y1, y2), 0) - np.minimum(np.minimum(y1, y2), 0)
Mp, mp = np.maximum(Wp, Hp), np.minimum(Wp, Hp)
P_alpha = ((2 * Mp - mp) / (12 * Mp ** 3)).sum() * (math.pi / 2 / Nb)
I_polar = P_alpha / (math.hypot(*z) * math.hypot(*y))
assert abs(I_mid / I_float - 1) < 1e-6 and abs(I_polar / I_float - 1) < 1e-8
print(f"checks: int w = {I_exact} = {I_float:.12f}; midpoint {I_mid:.12f}; P(alpha_z)/(|z||y|) = {I_polar:.12f}")

# ---- validation 3: Riemann sums S_n / n^4 approach the integral within the Lemma 4.1(b) bound ----
def S_n(m):
    tot = 0
    for t in range(1, m):
        ss = np.arange(1, m, dtype=np.int64)
        Wv = 3 * ss + 2 * t
        Hv = np.maximum(2 * ss, 3 * t)
        tot += int((np.clip(m - Wv, 0, None) * np.clip(m - Hv, 0, None)).sum())
    return tot


bound_c = 24 * (1 / math.hypot(*z) + 1 / math.hypot(*y))
riemann = []
for m in (24, 240, 2400, 24000):
    r = S_n(m) / m ** 4
    assert abs(r - I_float) <= bound_c / m
    riemann.append((m, r))
    print(f"   n={m:6d}: S_n/n^4 = {r:.10f}  diff {r - I_float:+.3e}  (Lemma 4.1(b) bound {bound_c / m:.2e})")
S24 = S_n(n)
assert S24 == sum((n - W_lin(s, t)) * (n - H_lin(s, t)) for s, t in pos)

# ---- the exact Riemann-sum identity behind panels B and C ----
# W, H are 1-homogeneous, so (n-W(s,t))(n-H(s,t)) / n^2 = w(s/n, t/n) and  n^-4 S_n = n^-2 * sum_{s,t>=1} w(s/n, t/n).
from fractions import Fraction


def w_exact(xi, eta):
    W, H = 3 * xi + 2 * eta, max(2 * xi, 3 * eta)
    return max(Fraction(0), 1 - W) * max(Fraction(0), 1 - H)


for m in (24, 96):
    lhs = Fraction(S_n(m), m ** 4)
    rhs = sum(w_exact(Fraction(s, m), Fraction(t, m)) for s in range(1, m) for t in range(1, m)) / m ** 2
    assert lhs == rhs
print("checks: n^-4 S_n = n^-2 sum w(s/n,t/n) exactly for n = 24, 96")
S96 = S_n(96) / 96 ** 4

# ---- drawing (v2: 2x2, one colour scale = w, labels on the lines, legend removed) ----
from matplotlib.colors import Normalize
cmap = plt.get_cmap("cividis")
norm = Normalize(0, 1)
fig, axs = plt.subplots(2, 2, figsize=(DOUBLE, 6.3))
axA, axB, axC, axD = axs.ravel()

# Panel A: integer pairs
region = [(0, 0), (n / 3, 0), ((n - 2 * n / 3) / 3, n / 3), (0, n / 3)]
axA.add_patch(Polygon(region, closed=True, fc=BLUE, alpha=0.07, ec="none", zorder=0))
ss = np.linspace(0, 12, 100)
axA.plot(ss, (n - 3 * ss) / 2, color=BLUE, lw=1.0)
axA.axhline(n / 3, color=ORANGE, lw=1.0, ls=(0, (5, 2)))
axA.text(7.3, 3.2, r"$W=n$", color=BLUE, fontsize=10, rotation=-56)
axA.text(9.0, 8.25, r"$H=n$", color=ORANGE, fontsize=10)
wv = [(n - W_lin(s, t)) * (n - H_lin(s, t)) / n ** 2 for s, t in pos]
axA.scatter(*zip(*pos), c=wv, cmap=cmap, norm=norm, s=30, zorder=3, edgecolors=INK, linewidths=0.3)
axA.scatter(*zip(*bnd), s=30, facecolors="white", edgecolors=INK, linewidths=0.7, zorder=3)
axA.set_xlim(0, 12)
axA.set_ylim(0, 12)
axA.set_xticks(range(0, 13, 2))
axA.set_yticks(range(0, 13, 2))
axA.set_xlabel(r"$s$")
axA.set_ylabel(r"$t$")
axA.set_title(r"$\mathbf{A}$   integer pairs $(s,t)$, $n=24$", loc="left")


def cells(ax, m, val):
    edges = np.arange(0, m + 1) / m
    Z = np.full((m, m), np.nan)
    for s in range(1, m):
        for t in range(1, m):
            wv_ = float(w_exact(Fraction(s, m), Fraction(t, m)))
            if wv_ > 0:
                Z[t - 1, s - 1] = wv_
    ax.pcolormesh(edges, edges, np.ma.masked_invalid(Z), cmap=cmap, norm=norm,
                  edgecolors="white" if m <= 30 else "face", linewidth=0.4 if m <= 30 else 0, rasterized=m > 30)
    ax.set_title(r"$\mathbf{%s}$   $n=%d$:  $n^{-4}S_n=%.5f$" % ("B" if m == 24 else "C", m, val), loc="left")


def frame(ax):
    ax.plot([0, 1 / 3], [1 / 2, 0], color=BLUE, lw=1.0)
    ax.axhline(1 / 3, color=ORANGE, lw=1.0, ls=(0, (5, 2)))
    ax.set_xlim(0, 0.36)
    ax.set_ylim(0, 0.36)
    ax.set_xticks([0, 0.1, 0.2, 0.3])
    ax.set_yticks([0, 0.1, 0.2, 0.3])
    ax.set_xlabel(r"$\xi=s/n$")
    ax.set_ylabel(r"$\eta=t/n$")


cells(axB, 24, S24 / n ** 4)
frame(axB)
cells(axC, 96, S96)
frame(axC)
# Panel D: continuous weight
K2 = 700
sg = np.linspace(0, 0.36, K2)
SG, TG = np.meshgrid(sg, sg)
WG = np.clip(1 - 3 * SG - 2 * TG, 0, None) * np.clip(1 - np.maximum(2 * SG, 3 * TG), 0, None)
im = axD.pcolormesh(SG, TG, np.ma.masked_where(WG <= 0, WG), cmap=cmap, norm=norm, shading="auto", rasterized=True)
frame(axD)
axD.set_title(r"$\mathbf{D}$   $n\to\infty$:  $\iint f=%s\approx%.5f$" % (sp.latex(I_exact), I_float), loc="left")
for ax in (axA, axB, axC, axD):
    ax.set_aspect("equal")
    ax.tick_params(length=2)
fig.tight_layout(h_pad=1.6, w_pad=2.0)
fig.subplots_adjust(right=0.88)
cax = fig.add_axes([0.905, 0.25, 0.018, 0.5])
cb = fig.colorbar(im, cax=cax)
cb.set_label(r"$f(\xi,\eta)=(1-W)(1-H)$", fontsize=9)
save(fig, "fig4_multiplier_domain")

with open(os.path.join(OUT, "fig4_numbers.txt"), "w") as fh:
    fh.write(f"z={z} y={y} n={n} positive-weight pairs={len(pos)} boundary pairs={len(bnd)} S_24={S24}\n")
    fh.write(f"int w = {I_exact} = {I_float:.15f}; midpoint {I_mid:.15f}; polar P(alpha_z)/13 = {I_polar:.15f}\n")
    fh.write(f"n=96 S_n/n^4={S96:.12f}\n")
    for m, r in riemann:
        fh.write(f"n={m} S_n/n^4={r:.12f} diff={r - I_float:+.3e} bound={bound_c / m:.3e}\n")
