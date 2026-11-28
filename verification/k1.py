# File: k1.py
# Author: Xin Lu
# Date: 2026-11-19
# Description: Verify exact symbolic identities for the leading Taylor coefficients.

import sympy as sp
a=sp.symbols('a')
c=sp.sqrt(2/sp.pi)
mu=c*a/sp.sqrt(1+a**2); s=sp.sqrt(1-mu**2)
mup=c/(1+a**2)**sp.Rational(3,2); spp=-mu*mup/s
Phi=lambda x:(1+sp.erf(x/sp.sqrt(2)))/2
phi=lambda x:sp.exp(-x**2/2)/sp.sqrt(2*sp.pi)
A=mu-s; B=mu+s
hp=(2*phi(B)*Phi(a*B)*(mup+spp)-2*phi(A)*Phi(a*A)*(mup-spp)-2*(phi(B)*phi(a*B)-phi(A)*phi(a*A))/(1+a**2))
d1=sp.simplify(sp.diff(hp,a).subs(a,0))
assert d1 == 0
print("h''(0) (= kappa_1) exact:",d1)
d3=sp.simplify(sp.diff(hp,a,3).subs(a,0)/6)
print("kappa_3 exact:",sp.simplify(d3)," =",sp.N(d3,20))
print("closed form 16(pi-3)phi(1)/(3pi^2) =",sp.N(16*(sp.pi-3)*sp.exp(-sp.Rational(1,2))/sp.sqrt(2*sp.pi)/(3*sp.pi**2),20))
assert sp.simplify(d3-16*(sp.pi-3)*sp.exp(-sp.Rational(1,2))/sp.sqrt(2*sp.pi)/(3*sp.pi**2)) == 0
print('symbolic identities VERIFIED')
