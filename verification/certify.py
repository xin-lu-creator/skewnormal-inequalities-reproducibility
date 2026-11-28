# File: certify.py
# Author: Xin Lu
# Date: 2026-11-19
# Description: Certify derivative signs on compact intervals and analytic tail constants.

from fractions import Fraction
from mpmath import iv
from src.ivnormal import normal_cdf

iv.dps = 50
ONE = iv.mpf(1)
C = iv.sqrt(2 / iv.pi)
SQRT2PI = iv.sqrt(2 * iv.pi)


def as_interval(a, b):
    """The exact rational closed interval [a,b], with outward rounding."""
    a, b = Fraction(a), Fraction(b)
    lo = iv.mpf(a.numerator) / a.denominator
    hi = iv.mpf(b.numerator) / b.denominator
    return iv.mpf([lo.a, hi.b])


def phi(x):
    return iv.exp(-(x*x)/2) / SQRT2PI


def hp(X):
    mu = C*X/iv.sqrt(ONE+X*X)
    s = iv.sqrt(ONE-mu*mu)
    mup = C/((ONE+X*X)*iv.sqrt(ONE+X*X))
    sp = -mu*mup/s
    A, B = mu-s, mu+s
    return (2*phi(B)*normal_cdf(X*B)*(mup+sp)
            -2*phi(A)*normal_cdf(X*A)*(mup-sp)
            -2*(phi(B)*phi(X*B)-phi(A)*phi(X*A))/(ONE+X*X))


def verify_range(lo, hi, sign, initial_width='0.01'):
    stack = [(Fraction(lo), Fraction(hi))]
    limit = Fraction(initial_width)
    count = 0
    integral = iv.mpf(0)
    extrema = None
    while stack:
        a, b = stack.pop()
        if b-a > limit:
            m = (a+b)/2
            stack.extend([(a,m),(m,b)])
            continue
        bound = hp(as_interval(a,b))
        if sign == 1:
            proved = bound.a > 0
            witness = bound.a
        else:
            proved = bound.b < 0
            witness = -bound.b
        if not proved:
            if b-a < Fraction(1,10**12):
                raise AssertionError(f'Cannot prove derivative sign on [{a}, {b}]')
            m = (a+b)/2
            stack.extend([(a,m),(m,b)])
            continue
        count += 1
        extrema = witness if extrema is None or witness < extrema else extrema
        if sign == 1:
            integral += as_interval(b-a,b-a)*bound.a
    return count, integral, extrema


def window_bound(a='4.82', b='4.88', pieces=200):
    a, b = Fraction(a), Fraction(b)
    sup = iv.mpf(0)
    for i in range(pieces):
        low = a + (b-a)*i/pieces
        high = a + (b-a)*(i+1)/pieces
        v = hp(as_interval(low,high))
        absv = max(abs(v.a),abs(v.b))
        if absv > sup: sup = absv
    return sup


def verify_large_shape_constants():
    # All inequalities are at alpha=10; mu increases, sigma decreases,
    # and A=mu-sigma increases for alpha>=10.
    X=iv.mpf(10)
    mu=C*X/iv.sqrt(ONE+X*X)
    sigma=iv.sqrt(ONE-mu*mu)
    A=mu-sigma
    assert mu.a > iv.mpf('0.7939')
    assert sigma.b < iv.mpf('0.6081')
    assert A.a > iv.mpf('0.185908')
    assert (A*A/2).a > iv.mpf('0.01728')
    upper_coefficient=ONE/(iv.mpf('0.7939')*(ONE+iv.mpf('0.7939')/iv.mpf('0.6081')))
    assert upper_coefficient.b < iv.mpf('0.5465')
    assert (iv.sqrt(2*iv.pi)/2).a > iv.mpf('1.2533')
    print('CERTIFIED: analytic tail constants at alpha=10')


if __name__ == '__main__':
    verify_large_shape_constants()
    n1, area, margin1 = verify_range('0.3','4.82',+1)
    n2, _, margin2 = verify_range('4.88','10',-1)
    peak = window_bound()
    cost = as_interval(Fraction(3,50), Fraction(3,50))*peak
    assert area.a > iv.mpf('0.00525')
    assert cost.b < iv.mpf('0.00000294')
    assert (area-cost).a > 0
    print('positive interval [0.3, 4.82]:', n1, 'pieces')
    print('lower bound for h(4.82)-h(0.3):', area)
    print('minimum certified derivative margin:', margin1)
    print('negative interval [4.88, 10]:', n2, 'pieces')
    print('minimum certified negative derivative margin:', margin2)
    print('sup |h\'| on [4.82,4.88]:', peak)
    print('integrated uncertainty on [4.82,4.88]:', cost)
    print('remaining strict positive margin:', area-cost)
    print('CERTIFIED: compact-range inequalities')
