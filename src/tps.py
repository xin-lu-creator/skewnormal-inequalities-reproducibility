# File: tps.py
# Author: Xin Lu
# Date: 2026-11-19
# Description: Compute interval Taylor coefficients for the derivative of one-standard-deviation coverage.

from mpmath import iv
iv.dps=60
N=26  # number of coefficients (orders 0..N-1)
class S:
    def __init__(s,c): s.c=(list(c)+[iv.mpf(0)]*N)[:N]
    @staticmethod
    def const(x): return S([iv.mpf(x)])
    def __add__(s,o): o=o if isinstance(o,S) else S.const(o); return S([x+y for x,y in zip(s.c,o.c)])
    __radd__=__add__
    def __neg__(s): return S([-x for x in s.c])
    def __sub__(s,o): return s+(-(o if isinstance(o,S) else S.const(o)))
    def __rsub__(s,o): return S.const(o)-s
    def __mul__(s,o):
        if not isinstance(o,S): return S([x*o for x in s.c])
        r=[iv.mpf(0)]*N
        for i,x in enumerate(s.c):
            if x==0: continue
            for j in range(N-i): r[i+j]+=x*o.c[j]
        return S(r)
    __rmul__=__mul__
    def inv(s):
        r=[iv.mpf(0)]*N; r[0]=1/s.c[0]
        for k in range(1,N): r[k]=-sum(s.c[j]*r[k-j] for j in range(1,k+1))/s.c[0]
        return S(r)
    def __truediv__(s,o): return s*(o.inv() if isinstance(o,S) else S.const(1/iv.mpf(o)))
    def deriv(s): return S([s.c[k]*k for k in range(1,N)])
    def integ(s,c0): return S([c0]+[s.c[k-1]/k for k in range(1,N)])
def sexp(f):
    g=[iv.mpf(0)]*N; g[0]=iv.exp(f.c[0]); fd=[f.c[k]*k for k in range(N)]
    for k in range(1,N): g[k]=sum(fd[j]*g[k-j] for j in range(1,k+1))/k
    return S(g)
def ssqrt(f):
    g=[iv.mpf(0)]*N; g[0]=iv.sqrt(f.c[0])
    for k in range(1,N): g[k]=(f.c[k]-sum(g[j]*g[k-j] for j in range(1,k)))/(2*g[0])
    return S(g)
def serf(f):
    # All erf arguments in the coefficient calculation vanish at alpha=0.
    # Thus erf(f(0))=erf(0)=0 exactly; no approximate special-function call.
    assert f.c[0].a == 0 and f.c[0].b == 0
    d=sexp(-(f*f))*f.deriv()*(2/iv.sqrt(iv.pi))
    return d.integ(iv.mpf(0))
al=S([0,1]); one=S.const(1)
c=iv.sqrt(2/iv.pi)
mu=(al*c)/ssqrt(one+al*al); sg=ssqrt(one-mu*mu)
mup=(ssqrt(one+al*al)*(one+al*al)).inv()*c; sgp=-(mu*mup)/sg
Phi=lambda x:(one+serf(x*(1/iv.sqrt(2))))*0.5
phi=lambda x:sexp(-(x*x)*0.5)*(1/iv.sqrt(2*iv.pi))
A=mu-sg; B=mu+sg
hp=(2*phi(B)*Phi(al*B)*(mup+sgp)-2*phi(A)*Phi(al*A)*(mup-sgp)-2*(phi(B)*phi(al*B)-phi(A)*phi(al*A))/(one+al*al))
if __name__ == '__main__':
    for k in range(N):
        print(k, hp.c[k])
    kap=16*(iv.pi-3)/(3*iv.pi**2)*iv.exp(iv.mpf('-0.5'))/iv.sqrt(2*iv.pi)
    assert hp.c[3].a <= kap.b and hp.c[3].b >= kap.a
    print('kappa closed:', kap)
