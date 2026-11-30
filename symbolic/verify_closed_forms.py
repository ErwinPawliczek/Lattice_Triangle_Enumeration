#!/usr/bin/env python3
"""Exact rational/algebraic checks of named constants and Euler factors."""
import sympy as s
x=s.symbols('x', real=True)
# Right angle: polynomial decomposition and integral.
P=(x**4-4*x**3+6*x**2-4*x+6)/(24*(1+x**2))
Ppf=(x**2-4*x+5)/24+1/(24*(1+x**2))
assert s.cancel(P-Ppf)==0
assert s.simplify(s.integrate(Ppf,(x,0,1))-(s.Rational(5,36)+s.pi/96))==0
assert s.simplify(8*(s.Rational(5,36)+s.pi/96)-(s.Rational(10,9)+s.pi/12))==0
# 45 degree integrands and partial fractions.
L1=-(3*x**2+8*x-5)/(24*(x-1)**2)
R1=-s.Rational(1,8)-s.Rational(7,12)/(x-1)-s.Rational(1,4)/(x-1)**2
L2=-((x**2-2*x-1)*(x**2+4*x+5))/(24*(x+1)**3)
R2=(1-x)/24+1/(6*(x+1))+1/(6*(x+1)**2)-1/(6*(x+1)**3)
assert s.cancel(L1-R1)==0 and s.cancel(L2-R2)==0
I1=s.integrate(R1,(x,-1,0)); I2=s.integrate(R2,(x,0,1))
assert s.simplify(I1-(-s.Rational(1,4)+7*s.log(2)/12))==0
assert s.simplify(I2-(s.Rational(1,24)+s.log(2)/6))==0
assert s.simplify(4*(I1+I2)-(3*s.log(2)-s.Rational(5,6)))==0
# 135 degree integrands and partial fractions.
L3=(x**4+2*x**3+4*x**2-6*x+3)/(24*(x-1)**2*(1+x**2))
R3=s.Rational(1,24)+1/(6*(1+x**2))+1/(6*(x-1))+1/(12*(x-1)**2)
L4=-(x**4-3*x**3-2*x**2-5*x-3)/(24*(x+1)**2*(1+x**2))
R4=-s.Rational(1,24)+1/(24*(1+x**2))+5/(24*(x+1))-1/(12*(x+1)**2)
assert s.cancel(L3-R3)==0 and s.cancel(L4-R4)==0
I3=s.integrate(R3,(x,-1,0)); I4=s.integrate(R4,(x,0,1))
assert s.simplify(I3-(s.Rational(1,12)+s.pi/24-s.log(2)/6))==0
assert s.simplify(I4-(-s.Rational(1,12)+s.pi/96+5*s.log(2)/24))==0
assert s.simplify(4*(I3+I4)-(5*s.pi/24+s.log(2)/6))==0
# E(N)=prod_{r|N, r prime congruent 1 mod 4}(1+1/r), exact fractions.
from fractions import Fraction
def E(n):
    ans=Fraction(1)
    for ell,k in s.factorint(n).items():
        ans*=Fraction(ell+1+k*(ell-1),ell+1)
    return ans
assert E(1)==Fraction(1,1)
assert E(2)==Fraction(4,3)
assert E(25)==Fraction(7,3)
assert E(50)==Fraction(28,9)
assert E(130)==Fraction(260,63)
print('Verified named integrals, partial fractions, coefficients, and E(N) exactly.')
