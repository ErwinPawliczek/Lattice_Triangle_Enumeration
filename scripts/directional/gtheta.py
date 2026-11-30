"""G(theta) and C_{p,q} for the figures (2026-11-24).

Definition (manuscript eq. (1.2)): P(alpha) = int int_{rho1,rho2>0} (1-W)^+(1-H)^+, G(theta) = int_0^{2pi} P(alpha) d alpha,
W, H = width/height of the bounding box of {0, rho1 e^{i alpha}, rho2 e^{i(alpha+theta)}}.
Evaluation: polar coordinates (rho1, rho2) = r (cos b, sin b). W, H are 1-homogeneous, and
int_0^inf (1 - r M)^+ (1 - r m)^+ r dr = (2M - m) / (12 M^3),  M = max(W1, H1), m = min(W1, H1)  (W1, H1 at r = 1),
so G = int_0^{2pi} d alpha int_0^{pi/2} db (2M - m)/(12 M^3). Spans are invariant under alpha -> alpha + pi, so
G = 2 int_0^{pi}. Midpoint rule at two resolutions + Richardson (h^2), the scheme of referee/G_quad.c,
re-implemented here in NumPy. Checked against the closed forms at 45, 90 and 135 degrees (see LOCKED)."""
import math
import numpy as np

LOCKED = {(1, 1): 1.010057268928804, (0, 1): 0.834629500707480, (-1, 1): 0.624157134003228}


def _G_mid(theta, Na, Nb):
    al = (np.arange(Na) + 0.5) * (math.pi / Na)            # alpha in (0, pi)
    be = (np.arange(Nb) + 0.5) * (math.pi / 2 / Nb)        # b in (0, pi/2)
    c, s = np.cos(be)[None, :], np.sin(be)[None, :]
    ca, sa = np.cos(al)[:, None], np.sin(al)[:, None]
    cy, sy = np.cos(al + theta)[:, None], np.sin(al + theta)[:, None]
    x1, x2 = c * ca, s * cy
    y1, y2 = c * sa, s * sy
    W = np.maximum(np.maximum(x1, x2), 0) - np.minimum(np.minimum(x1, x2), 0)
    H = np.maximum(np.maximum(y1, y2), 0) - np.minimum(np.minimum(y1, y2), 0)
    M = np.maximum(W, H)
    m = np.minimum(W, H)
    f = (2 * M - m) / (12 * M ** 3)
    return 2 * f.sum() * (math.pi / Na) * (math.pi / 2 / Nb)


def G(theta, N=2048):
    g1 = _G_mid(theta, N, N // 2)
    g2 = _G_mid(theta, 2 * N, N)
    return (4 * g2 - g1) / 3


def E(N0):
    e, n, l = 1.0, N0, 2
    while l * l <= n:
        k = 0
        while n % l == 0:
            n //= l
            k += 1
        if k:
            e *= 1 + k * (l - 1) / (l + 1)
        l += 1
    if n > 1:
        e *= 1 + (n - 1) / (n + 1)
    return e


def E_divisor_sum(N0):
    """Independent form: sum_{h | N0} phi(h)/psi(h)."""
    def factor(h):
        f, l = {}, 2
        while l * l <= h:
            while h % l == 0:
                f[l] = f.get(l, 0) + 1
                h //= l
            l += 1
        if h > 1:
            f[h] = f.get(h, 0) + 1
        return f
    tot = 0.0
    for h in range(1, N0 + 1):
        if N0 % h:
            continue
        phi = psi = float(h)
        for l in factor(h):
            phi *= 1 - 1 / l
            psi *= 1 + 1 / l
        tot += phi / psi
    return tot


def C(p, q, N=2048):
    N0 = p * p + q * q
    return 6 / math.pi ** 2 * E(N0) * G(math.atan2(q, p), N) / math.sqrt(N0)


if __name__ == "__main__":
    for (p, q), ref in LOCKED.items():
        for N in (512, 1024, 2048):
            c = C(p, q, N)
            print(p, q, N, f"{c:.15f}", f"rel {c / ref - 1:+.2e}")
