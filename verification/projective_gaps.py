"""Certify Simes bounds on ordered triples of planar line directions.

Run with Python 3.9+ and NumPy. Every bounding comparison is integer/rational.
"""

import argparse
from fractions import Fraction as F
from functools import lru_cache
from itertools import permutations
from math import factorial
from statistics import NormalDist
import numpy as np

# Line directions and integration angles are measured in units of pi.

# (name, grid denominator, first and last minimum gap, cell count, level band)
CASES = [
    ("1-2", 2880, 16, 32, 1536, F(1, 2**52), F(127, 128)),
    ("2-4", 1440, 16, 32, 1024, F(1, 2**27), F(127, 128)),
    ("4-8", 720, 16, 32, 768, F(1, 2**15), F(127, 128)),
    ("8-16", 360, 16, 32, 512, F(1, 2**9), F(127, 128)),
    ("16-30", 180, 16, 30, 512, F(1, 2**5), F(127, 128)),
    ("30-60", 120, 20, 41, 256, F(1, 10), F(999, 1000)),
]
N = 32768
SCALE = 10**6
PREC = 10**9
RES = 32768


@lru_cache(None)
def qlower(t):
    cut = max(0, int(-NormalDist().inv_cdf(float(t) / 2) * SCALE))
    while cut:
        z = F(cut, SCALE)
        if t <= F(1, 10):
            # Odd convergent of the normal Mills ratio is a lower bound.
            tail = F(0)
            for n in range(31, 0, -1):
                tail = n / (z + tail)
            mills = 1 / (z + tail)
            W = 10**55
            x = z * z / 2
            base = W - (W * x.numerator + x.denominator * (1 << 40) - 1) // (
                x.denominator * (1 << 40)
            )
            assert base > 0
            for _ in range(40):
                base = base * base // W
            if F(797884, 10**6) * F(base, W) * mills >= t:
                return cut
        else:
            poly = sum(
                (-1) ** j * z ** (2 * j + 1) / (2**j * factorial(j) * (2 * j + 1))
                for j in range(17)
            )
            if F(7979, 10000) * poly <= 1 - t:
                return cut
        cut -= min(cut, 10)
    return 0


def make_tables():
    # pi < 355/113. Use the sine Taylor upper bound at the true argument,
    # then a Lipschitz bound from the smaller angle 333*k/(106*N).
    pi_lo, pi_hi = F(333, 106), F(355, 113)
    assert F(797884, 10**6) ** 2 * pi_hi < 2 < F(7979, 10000) ** 2 * pi_lo
    # Certify the two transcendental constants used in the shifted table.
    l2_hi = F(693147181, 10**9)
    assert sum(l2_hi**k / factorial(k) for k in range(15)) > 2
    e4_upper = sum(F(4) ** k / factorial(k) for k in range(29))
    e4_upper += F(4) ** 29 / factorial(29) / (1 - F(4, 30))
    assert e4_upper < F(54598151, 10**6)
    sin = []
    for k in range(N // 2 + 1):
        x = pi_lo * k / N
        poly = sum(
            (-1) ** j * x ** (2 * j + 1) / factorial(2 * j + 1) for j in range(7)
        )
        val = SCALE * (poly + (pi_hi - pi_lo) * k / N)
        sin.append(min(SCALE, -(-val.numerator // val.denominator)))
    # Upper for exp(4), followed by directed updates at higher precision.
    # Index j encloses exp(4-j/RES) in units of PREC.
    W = 10**36
    vals = []
    num = 2 * RES**2 - 2 * RES + 1
    den = 2 * RES**2
    bound = 54598151 * W // 10**6
    for j in range(20 * RES + 1):
        vals.append((bound * PREC + W - 1) // W)
        bound = (bound * num + den - 1) // den
    return np.array(sin, dtype=np.int64), np.array(vals, dtype=np.int64)


def gap_boxes(D, X0, X1):
    GAP_MIN, GAP_MAX = X0, D // 2
    # If sorted gaps x<=y<=z sum to 1 and every gap is in this range,
    # some (closed) box in this list contains (x,y,z).
    out = []
    for x in range(X0, X1):
        for y in range(max(x, D // 2 - x - 1), min(GAP_MAX, (D - x) // 2 + 1)):
            lo = max(y, D - x - y - 2, GAP_MIN)
            hi = min(D - x - y, GAP_MAX)
            if lo <= hi:
                out.append(((x, x + 1), (y, y + 1), (lo, hi)))
    return out


def certify_case(case, sin, exp):
    name, D, X0, X1, BINS, low, high = case
    # Prove the low-level analytic bridge at the left endpoint for each
    # range below 30 degrees; sin(2 delta) increases there.
    if name != "30-60":
        x = F(2 * X0, D) * F(333, 106)
        sin_lower = x - x**3 / 6
        assert sin_lower * F(qlower(low), SCALE) ** 2 / 2 > F(11, 10)
    boxes = gap_boxes(D, X0, X1)
    # y is in [0,1], with nodes j^2/BINS^2. The cell angle is pi*u*y/2.
    nodes = np.arange(BINS + 1, dtype=np.int64) ** 2
    ylo, yhi = nodes[:-1], nodes[1:]
    weights = yhi - ylo
    H = 2 * BINS**2
    angle_den = H * D

    def upper_sine(l, h):
        # Reflect about pi/2; interval may straddle the maximum.
        a = np.minimum(np.minimum(h, angle_den - l), angle_den // 2)
        idx = (N * a + angle_den - 1) // angle_den
        return sin[idx]

    pairs = sorted({(u, v) for box in boxes for u, v, _ in permutations(box)})
    ids = {key: i for i, key in enumerate(pairs)}
    dens = []
    for (ul, uh), (vl, vh) in pairs:
        A = upper_sine(ul * ylo, uh * yhi)
        B = upper_sine(ul * (H - yhi), uh * (H - ylo))
        C = upper_sine(H * vl + ul * ylo, H * vh + uh * yhi)
        ordered = np.sort(np.stack((A, B, C)), axis=0)[::-1]
        assert ordered.min() > 0
        dens.append(2 * ordered**2)
    d = np.stack(dens, axis=1)
    ix = np.array([[ids[(u, v)] for u, v, _ in permutations(box)] for box in boxes])
    weight_lo = np.array([[u[0] for u, _, _ in permutations(box)] for box in boxes])
    weight_hi = np.array([[u[1] for u, _, _ in permutations(box)] for box in boxes])
    denom = 2 * D * BINS**2 * PREC
    # Each of the six sectors has weight at most 1/2. Bounds below also
    # cover the overly wide boxes touching the ordered-parameter boundary.
    # Fall back to arbitrary-precision integer products when weighting sectors.
    exact_sum_dtype = object if 6 * D * BINS**2 * 55 * PREC >= 2**63 else np.int64
    weight_hi = weight_hi.astype(exact_sum_dtype)
    weight_lo = weight_lo.astype(exact_sum_dtype)
    assert 55 * BINS**2 * PREC < 2**63
    assert N * angle_den < 2**63

    @lru_cache(None)
    def upper(level):
        qs = [qlower(level * k / 3) for k in (1, 2, 3)]
        nq = [q * q * RES for q in qs]
        assert max(nq) < 2**63
        j = np.minimum(np.minimum(nq[0] // d[0], nq[1] // d[1]), nq[2] // d[2])
        # Bound 2**power times the probability directly at tiny levels.
        power = max(
            0, level.denominator.bit_length() - level.numerator.bit_length() - 1
        )
        shift = (power * RES * 693147181 + 10**9 - 1) // 10**9
        j = j - shift + 4 * RES
        assert j.min() >= 0
        sums = exp[np.minimum(j, len(exp) - 1)] @ weights
        reject = (weight_hi * sums[ix]).sum(axis=1)
        if power:
            return F(int(reject.max()), denom * (1 << power))
        accept = (weight_lo * (BINS**2 * PREC - sums[ix])).sum(axis=1)
        return F(int(np.minimum(reject, denom - accept).max()), denom)

    stack = [(low, high)]
    margins = []
    while stack:
        l, h = stack.pop()
        margin = l - upper(h)
        if margin > 0:
            margins.append(margin)
        else:
            if h - l < h / 10**7:
                raise ArithmeticError((float(h), float(margin)))
            mid = (h + l) / 2
            stack.extend(((l, mid), (mid, h)))
    print("minimum gap in degrees:", name)
    print("gap boxes:", len(boxes))
    print("level intervals:", len(margins))
    print("angular cells per half-gap:", BINS)
    print("minimum rational margin:", min(margins))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", choices=[c[0] for c in CASES])
    choice = parser.parse_args().case
    sines, exponentials = make_tables()
    for case in CASES:
        if choice is None or case[0] == choice:
            certify_case(case, sines, exponentials)
