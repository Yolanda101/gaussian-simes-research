"""Verify the two-sided Simes inequality on [1/4, 99/100] for the A2 frame.

All comparisons are integer/rational. NormalDist proposes a quantile only.
Run with Python 3.9+ and use an ordinary (non-optimized) interpreter.
"""
from fractions import Fraction as F
from statistics import NormalDist
from math import factorial
from functools import lru_cache
from array import array

BINS = 2048
SCALE = 10**9
PREC = 10**14
RES = 32768
MAX_X = 16
PI_LO = F(333,106)
GAUSS_UP = F(7979,10000)
assert GAUSS_UP**2 * PI_LO > 2


def ceil(v):
    return -(-v.numerator // v.denominator)


def cos_upper(turns):
    # cos decreases on [0, pi/2]. Use a lower bound on its argument.
    x = PI_LO * turns
    assert 0 <= turns <= F(1,2)
    upper = sum((-1)**k * x**(2*k) / factorial(2*k) for k in range(7))
    return min(SCALE, ceil(SCALE * upper))


def enclosed_quantile_lower(t):
    cut = int(NormalDist().inv_cdf(1-float(t)/2) * SCALE)
    while cut > 0:
        z = F(cut,SCALE)
        # Integrate the even-order Taylor upper bound for exp(-u^2/2).
        total = sum((-1)**k * z**(2*k+1) /
                    (2**k * factorial(k) * (2*k+1)) for k in range(17))
        if GAUSS_UP * total <= 1-t:
            return cut
        cut -= max(1, SCALE // 100000)
    return 0


def exp_table():
    # Entries are uppers for PREC * exp(-j/RES). Round each update up.
    den = 2 * RES**2
    num = den - 2*RES + 1
    vals = array('Q',[PREC])
    for j in range(MAX_X*RES):
        vals.append((vals[-1]*num + den-1)//den)
    return vals


def angular_bounds():
    # On a sector theta in [0,pi/6], ordered absolute projections are
    # cos(theta), cos(pi/3-theta), cos(pi/3+theta).
    for i in range(BINS):
        lo, hi = F(i, 6*BINS), F(i+1, 6*BINS)
        yield tuple(2*x*x for x in (cos_upper(lo), cos_upper(F(1,3)-hi),
                                    cos_upper(F(1,3)+lo)))


def verify():
    if not __debug__:
        raise RuntimeError("Enable assertion checks.")
    exp = exp_table()
    angles = tuple(angular_bounds())
    @lru_cache(None)
    def upper(level):
        nums = [RES*enclosed_quantile_lower(level*k/3)**2 for k in (1,2,3)]
        mass = 0
        for den in angles:
            j = min(num//de for num, de in zip(nums,den))
            mass += exp[min(j,len(exp)-1)]
        return F(mass,BINS*PREC)

    pending = [(F(1,4),F(99,100))]
    margins = []
    while pending:
        lo, hi = pending.pop()
        gap = lo-upper(hi)
        if gap > 0:
            margins.append(gap)
        else:
            assert hi-lo>F(1,10**7), (lo,hi)
            mid=(hi+lo)/2
            pending.extend([(lo,mid),(mid,hi)])
    g=min(margins)
    print("certified level intervals:",len(margins))
    print("smallest lower-endpoint margin:",g)
    print("angular bins:",BINS)
    assert g>0


if __name__ == '__main__':
    verify()
