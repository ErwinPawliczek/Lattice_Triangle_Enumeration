"""Independent placement-integral evaluation of G(theta).

Uses the radial reduction in the figure brief and tensor Gauss-Legendre
quadrature on alpha,beta in [0,pi/2], with square quarter-turn symmetry.
The reported order difference is an empirical quadrature error indicator,
not a rigorous bound.
"""
import math
import numpy as np
from scipy.special import roots_legendre
from scipy.integrate import quad

_GL_CACHE = {}


def _nodes(order):
    if order not in _GL_CACHE:
        x, w = roots_legendre(order)
        _GL_CACHE[order] = ((x + 1) * math.pi / 4,
                            w * math.pi / 4)
    return _GL_CACHE[order]


def G_quadrature(theta: float, order: int = 192, alpha_block: int = 32) -> float:
    """Evaluate G(theta) by the independent two-variable placement integral."""
    theta = float(theta)
    if not 0 <= theta <= math.pi:
        raise ValueError("theta must lie in [0, pi]")
    x, weights = _nodes(int(order))
    cb = np.cos(x)[None, :]
    sb = np.sin(x)[None, :]
    total = 0.0
    for lo in range(0, order, alpha_block):
        hi = min(order, lo + alpha_block)
        alpha = x[lo:hi, None]
        ux = cb * np.cos(alpha)
        vx = sb * np.cos(alpha + theta)
        uy = cb * np.sin(alpha)
        vy = sb * np.sin(alpha + theta)
        W = np.maximum(0.0, np.maximum(ux, vx)) - np.minimum(0.0, np.minimum(ux, vx))
        H = np.maximum(0.0, np.maximum(uy, vy)) - np.minimum(0.0, np.minimum(uy, vy))
        M = np.maximum(W, H)
        m = np.minimum(W, H)
        rho = (2.0 * M - m) / (12.0 * M**3)
        total += np.sum(rho * weights[lo:hi, None] * weights[None, :])
    return float(4.0 * total)


def G_with_indicator(theta: float, order: int = 192):
    """Return G(order) and |G(2*order)-G(order)| as an error indicator."""
    low = G_quadrature(theta, order)
    high = G_quadrature(theta, 2 * order)
    return high, abs(high - low)


def G_adaptive_quad(theta: float, epsabs: float = 2e-9) -> float:
    """Independent nested adaptive integration of the polar placement formula.

    This scalar SciPy QUADPACK route is used as an independent cross-check
    against the tensor Gauss-Legendre implementation, not for all plot samples.
    """
    theta = float(theta)
    def rho(alpha, beta):
        ux=math.cos(beta)*math.cos(alpha); vx=math.sin(beta)*math.cos(alpha+theta)
        uy=math.cos(beta)*math.sin(alpha); vy=math.sin(beta)*math.sin(alpha+theta)
        W=max(0.0,ux,vx)-min(0.0,ux,vx)
        H=max(0.0,uy,vy)-min(0.0,uy,vy)
        M=max(W,H); m=min(W,H)
        return (2*M-m)/(12*M**3)
    def alpha_integrand(alpha):
        return quad(lambda beta: rho(alpha,beta),0,math.pi/2,epsabs=epsabs/4,epsrel=epsabs/4,limit=160)[0]
    return float(4*quad(alpha_integrand,0,math.pi/2,epsabs=epsabs,epsrel=epsabs,limit=160)[0])
