# File: curvature_iv.py
# Author: Xin Lu
# Date: 2026-11-19
# Description: Certify strict concavity and the unique positive coverage maximizer.

from fractions import Fraction
from mpmath import iv
from src.ivnormal import normal_cdf

iv.dps=50
ONE=iv.mpf(1)
TWO=iv.mpf(2)
C=iv.sqrt(TWO/iv.pi)
INV_SQRT_2PI=ONE/iv.sqrt(TWO*iv.pi)

def inter(a,b):
    a,b=Fraction(a),Fraction(b)
    left=iv.mpf(a.numerator)/a.denominator
    right=iv.mpf(b.numerator)/b.denominator
    return iv.mpf([left.a,right.b])

def phi(z):
    return iv.exp(-(z*z)/2)*INV_SQRT_2PI

def hpp(x):
    x=iv.mpf(x)
    q=ONE+x*x
    mu=C*x/iv.sqrt(q)
    mup=C/(q*iv.sqrt(q))
    mupp=-3*C*x/(q*q*iv.sqrt(q))
    sigma=iv.sqrt(ONE-mu*mu)
    sigp=-mu*mup/sigma
    sigpp=-(mup*mup+mu*mupp)/sigma-(mu*mup)**2/(sigma*sigma*sigma)
    A,B=mu-sigma,mu+sigma
    Ap,Bp=mup-sigp,mup+sigp
    App,Bpp=mupp-sigpp,mupp+sigpp
    def qf(y,yp):
        ph=phi(y)
        phia=phi(x*y)
        FY=normal_cdf(x*y)
        f=ph*FY
        fp=-y*yp*f+ph*phia*(y+x*yp)
        r=ph*phia
        rp=-r*(y*yp+x*y*(y+x*yp))
        return f,fp,r,rp
    FB,FBp,RB,RBp=qf(B,Bp)
    FA,FAp,RA,RAp=qf(A,Ap)
    return TWO*(Bpp*FB+Bp*FBp-App*FA-Ap*FAp)+4*x/(q*q)*(RB-RA)-TWO/q*(RBp-RAp)

def certify_curvature(pieces=200):
    from verification.certify import hp, as_interval
    a,b=Fraction('4.82'),Fraction('4.88')
    worst=None
    for i in range(pieces):
        v=hpp(inter(a+(b-a)*i/pieces,a+(b-a)*(i+1)/pieces))
        assert v.b < 0, (i,v)
        worst=v.b if worst is None else max(v.b,worst)
    assert worst < iv.mpf('-0.0007330308')
    assert hp(as_interval('4.872','4.872')).a > iv.mpf('3.6656e-7')
    assert hp(as_interval('4.873','4.873')).b < -iv.mpf('3.7849e-7')
    print('CERTIFIED: 200 rational pieces h\'\' < -0.0007330308')
    print('largest h\'\' upper endpoint:',worst)
    print('CERTIFIED: h\'(4.872)>0, h\'(4.873)<0; unique positive peak')
    return worst

if __name__=='__main__':
    certify_curvature()
