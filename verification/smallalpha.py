# File: smallalpha.py
# Author: Xin Lu
# Date: 2026-11-19
# Description: Certify derivative positivity on the small-shape interval.

from mpmath import iv
iv.dps=50
rho=iv.mpf('0.6'); c=iv.sqrt(2/iv.pi); SQ=iv.sqrt(2*iv.pi)
# majorants on the closed disk |alpha|<=rho (all quantities are moduli)
den=1-rho**2                          # |1+a^2| >= 1-rho^2
Mmu=c*rho/iv.sqrt(den)                # |mu|
assert (Mmu**2).b<1
smax=iv.sqrt(1+Mmu**2); smin=iv.sqrt(1-Mmu**2)
Mmup=c/(den*iv.sqrt(den)); Msp=Mmu*Mmup/smin
MAB=Mmu+smax
phimax=lambda r: iv.exp(r**2/2)/SQ
Phimax=lambda r: iv.mpf(1)/2+r*iv.exp(r**2/2)/SQ
M=4*phimax(MAB)*Phimax(rho*MAB)*(Mmup+Msp)+4*phimax(MAB)*phimax(rho*MAB)/den
assert M.b < iv.mpf('33.75')
print("Cauchy majorant M < 33.75:",M)
from src import tps
iv.dps=50
coef=tps.hp.c
K=len(coef)  # 26 terms, orders 0..25
# Parity of h and the independent exact symbolic calculation in k1.py
# establish that the omitted coefficients k_0,k_1,k_2 vanish identically.
assert all(coef[j].a <= 0 <= coef[j].b for j in (0,1,2))
# need on (0,0.3]:  sum_{j=3}^{25} k_j a^{j-3}  -  M (a/rho)^K /(1-a/rho) / a^3  > 0
ok=True; worst=None; n=300
for i in range(n):
    # The subdivision is exactly [i/1000,(i+1)/1000].
    lo,hi=iv.mpf(i)/1000,iv.mpf(i+1)/1000
    X=iv.mpf([lo.a,hi.b])
    P=sum(coef[j]*X**(j-3) for j in range(3,K))
    R=M*X**(K-3)/rho**K/(1-X/rho)
    v=P-R
    worst=v.a if worst is None or v.a<worst else worst
    ok&= v.a>0
assert ok and worst > 0
print("Taylor+Cauchy certified on (0,0.3]; lower bound:",worst)
print("kappa_3 interval:",coef[3])
print("CERTIFIED: small-alpha inequality")
