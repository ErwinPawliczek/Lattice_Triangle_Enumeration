"""Exact arithmetic helpers for the Paper 1 figures."""
from fractions import Fraction
from math import gcd, isqrt


def factor_integer(n: int):
    """Return [(prime, exponent), ...] using exact trial division."""
    n = abs(int(n))
    if n == 0:
        raise ValueError("zero has no finite prime factorization")
    out = []
    d = 2
    while d * d <= n:
        if n % d == 0:
            k = 0
            while n % d == 0:
                n //= d
                k += 1
            out.append((d, k))
        d = 3 if d == 2 else d + 2
    if n > 1:
        out.append((n, 1))
    return out


def E_exact(N0: int) -> Fraction:
    """E(N0)=prod_{ell^k||N0}(1+k(ell-1)/(ell+1)), exactly."""
    N0 = int(N0)
    if N0 < 1:
        raise ValueError("N0 must be positive")
    value = Fraction(1)
    for ell, k in factor_integer(N0):
        value *= 1 + Fraction(k * (ell - 1), ell + 1)
    return value


def primitive(a: int, b: int) -> bool:
    return gcd(abs(int(a)), abs(int(b))) == 1
