# crosscheck_derivative.py
# Purpose: Numerically cross-check the analytic coverage derivative against
#          differentiation of an independently evaluated Owen-T CDF formula.
# Author: Xin Lu
# Date: 2026-11-28
# Requires: mpmath 1.3.0. This is a numerical check, not an interval proof.

import mpmath as mp

mp.mp.dps = 45
c = mp.sqrt(2/mp.pi)


def ncdf(x):
    return (1+mp.erf(x/mp.sqrt(2)))/2


def phi(x):
    return mp.exp(-x*x/2)/mp.sqrt(2*mp.pi)


def owens_t(x, alpha):
    f = lambda t: mp.exp(-x*x*(1+t*t)/2)/(1+t*t)
    return mp.quad(f, [0,alpha])/(2*mp.pi)


def coverage(alpha):
    mu = c*alpha/mp.sqrt(1+alpha*alpha)
    sd = mp.sqrt(1-mu*mu)
    a,b = mu-sd,mu+sd
    return ncdf(b)-ncdf(a)-2*(owens_t(b,alpha)-owens_t(a,alpha))


def analytic_hp(alpha):
    mu=c*alpha/mp.sqrt(1+alpha*alpha)
    sd=mp.sqrt(1-mu*mu)
    mup=c/(1+alpha*alpha)**mp.mpf('1.5')
    a,b=mu-sd,mu+sd
    return (2*mup*((1-mu/sd)*phi(b)*ncdf(alpha*b)
       -(1+mu/sd)*phi(a)*ncdf(alpha*a))
       -2*(phi(b)*phi(alpha*b)-phi(a)*phi(alpha*a))/(1+alpha*alpha))


def finite_diff_hp(alpha, eps=mp.mpf('0.0001')):
    return (coverage(alpha-2*eps)-8*coverage(alpha-eps)
          +8*coverage(alpha+eps)-coverage(alpha+2*eps))/(12*eps)


def main():
    for s in ('2','4.82','4.85','4.8725','4.88','8'):
        a=mp.mpf(s)
        analytic=analytic_hp(a)
        fd=finite_diff_hp(a)
        error=abs(analytic-fd)
        print(f'{s:>7s}: analytic={mp.nstr(analytic,18)}  Owen-T difference={mp.nstr(fd,18)}  abs error={mp.nstr(error,5)}')
        assert error < mp.mpf('1e-10')
    print('PASSED: all independent Owen-T numerical checks (not a proof)')

if __name__ == '__main__':
    main()
