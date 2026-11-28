# certify_k2.py
# Purpose: Certify the explicit two-standard-deviation coverage counterexample.
# Author: Xin Lu
# Date: 2026-11-28
# Derives a verified enclosure using monotone Riemann sums for Owen's T integral.
# Requires: mpmath 1.3.0 and ivnormal.py in the same directory.

from mpmath import iv
from src.ivnormal import normal_cdf

iv.dps = 40
ONE = iv.mpf(1)
ZERO = iv.mpf(0)
PI = iv.pi
ALPHA = iv.mpf('1.11')
C = iv.sqrt(2 / PI)
SQRT2PI = iv.sqrt(2 * PI)


def owen_twice(x, alpha, n=3000):
    """Enclose 2T(x,alpha) by upper/lower Riemann sums.

    2T(x,alpha) = integral_0^alpha exp(-x^2(1+t^2)/2)/[pi(1+t^2)] dt.
    The integrand is decreasing in t >= 0 for all real x.
    """
    x = iv.mpf(x)
    width = alpha / n
    x2 = x*x
    def f(t):
        t2 = t*t
        return iv.exp(-x2*(ONE+t2)/2) / (PI*(ONE+t2))
    middle = ZERO
    for j in range(1,n):
        middle += f(alpha * j/n)
    lower = width*(middle + f(alpha))
    upper = width*(middle + f(ZERO))
    return iv.mpf([lower.a, upper.b])


def skew_cdf(x, alpha, n):
    return normal_cdf(x) - owen_twice(x, alpha, n)


def main():
    mu = C*ALPHA / iv.sqrt(ONE+ALPHA*ALPHA)
    sd = iv.sqrt(ONE-mu*mu)
    lower_x, upper_x = mu-2*sd, mu+2*sd
    c2_alpha = skew_cdf(upper_x,ALPHA,3000)-skew_cdf(lower_x,ALPHA,3000)
    c2_zero = 2*normal_cdf(iv.mpf(2))-ONE
    gap = c2_alpha-c2_zero
    print('C2(1.11) in', c2_alpha)
    print('C2(0) in',c2_zero)
    print('C2(1.11)-C2(0) in',gap)
    assert gap.b < 0, 'Counterexample not yet certified'
    print('CERTIFIED: C2(1.11) < C2(0)')


if __name__ == '__main__':
    main()
