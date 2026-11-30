#!/usr/bin/env python3
"""Exact checks of the exceptional-arc discriminant and sample roots."""
import sympy as s
p,q,t=s.symbols('p q t', real=True)
f=q*t**2+q*t-(p-q)
Delta=s.discriminant(f,t)
assert s.factor(Delta)==q*(4*p-3*q)
r1=(-1+s.sqrt(4*p/q-3))/2
r2=(-1-s.sqrt(4*p/q-3))/2
assert s.simplify(r1+r2+1)==0
assert s.simplify(r1*r2-(1-p/q))==0
# Interior example (7,9): Delta=9 and roots -1/3,-2/3, both in (-1,0).
assert Delta.subs({p:7,q:9})==9
assert {s.simplify(r1.subs({p:7,q:9})),s.simplify(r2.subs({p:7,q:9}))}=={s.Rational(-1,3),s.Rational(-2,3)}
# Baker illustration angle (4,5): Delta=20 and roots lie in Q(sqrt(5)).
assert Delta.subs({p:4,q:5})==5
roots45=[s.simplify(r.subs({p:4,q:5})) for r in (r1,r2)]
assert set(roots45)=={(-5+s.sqrt(5))/10,(-5-s.sqrt(5))/10}
assert s.simplify(f.subs({p:4,q:5,t:roots45[0]}))==0
assert s.simplify(f.subs({p:4,q:5,t:roots45[1]}))==0
# The manuscript's non-rational algebraic part is recorded and checked as a
# distinct Q(sqrt(5)) component; this script does not reprove the log reduction.
alg=s.Rational(277,1200)-31*s.sqrt(5)/400
assert s.simplify(s.expand(alg).coeff(s.sqrt(5))-(-s.Rational(31,400)))==0
assert s.simplify(s.radsimp(alg)-alg)==0
print('Verified exceptional discriminant, root relations, and exact sample roots.')
