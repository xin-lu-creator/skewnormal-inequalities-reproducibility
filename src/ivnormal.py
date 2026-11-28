# File: ivnormal.py
# Author: Xin Lu
# Date: 2026-11-19
# Description: Enclose the standard normal cumulative distribution function with certified interval bounds.

from mpmath import iv

iv.dps = 50
HALF = iv.mpf('0.5')
ONE = iv.mpf(1)
SQRT2PI = iv.sqrt(2 * iv.pi)
TARGET = iv.mpf('1e-42')


def _cdf_nonnegative(z):
    """A validated interval for Phi(z), where z is a nonnegative point interval.

    For 0 <= z < 6, use the strictly positive series
    Phi(z) = 1/2 + phi(z) * sum_{k>=0} z^(2k+1)/(2k+1)!!.
    If t_k is the kth term, the tail beginning at t_{k+1} is bounded
    by t_{k+1}/(1-z^2/(2k+5)), provided the denominator is positive.

    For z >= 6, the Mills upper bound 1-Phi(z) <= phi(z)/z
    suffices to determine all derivative signs in the certificate.
    """
    z = iv.mpf(z)
    if z.a < 0:
        raise ValueError("Expected a nonnegative point interval")
    if z.a >= 6:
        ph = iv.exp(-(z*z)/2) / SQRT2PI
        lower = (ONE - ph/z).a
        return iv.mpf([lower, ONE.b])
    q = z*z
    ph = iv.exp(-q/2) / SQRT2PI
    term = z
    acc = term
    for k in range(220):
        nxt = term*q / (2*k+3)
        ratio = q / (2*k+5)
        if ratio.b < 1:
            tail = nxt / (ONE-ratio)
            if (ph*tail).b < TARGET:
                return HALF + ph*iv.mpf([acc.a, (acc+tail).b])
        acc += nxt
        term = nxt
    raise ArithmeticError("Normal CDF series remainder target not achieved")


def _cdf_point(z):
    z = iv.mpf(z)
    if z.b <= 0:
        return ONE - _cdf_nonnegative(-z)
    if z.a >= 0:
        return _cdf_nonnegative(z)
    raise ValueError("A point interval cannot straddle zero")


def normal_cdf(x):
    """Interval extension Phi([a,b]) subseteq [Phi(a)_lower, Phi(b)_upper]."""
    x = iv.mpf(x)
    left = _cdf_point(x.a)
    right = _cdf_point(x.b)
    return iv.mpf([left.a, right.b])


if __name__ == '__main__':
    from mpmath import mp
    mp.dps = 75
    for s in ('-6','-1','0','0.3','1','4','6','8'):
        enclosure = normal_cdf(iv.mpf(s))
        assert enclosure.a <= mp.ncdf(s) <= enclosure.b
        print(f'{s:>4s}  Phi in {enclosure}')
