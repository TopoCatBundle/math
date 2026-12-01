"""Exact rational interval proofs for the TV counterexamples in 研究报告.md.

Run with Python 3.9 or later. Only Python's standard library is used.
All inequalities, including the printed decimal enclosures, are outward rounded.
"""

from dataclasses import dataclass
from fractions import Fraction as Q
from functools import lru_cache
from math import factorial


SCALE = 10**35


def floor_q(x):
    return x.numerator // x.denominator


def ceil_q(x):
    return -floor_q(-x)


@dataclass(frozen=True)
class Interval:
    lo: Q
    hi: Q

    def __post_init__(self):
        if self.hi < self.lo:
            raise ValueError("inverted interval")

    def __add__(self, other):
        return outward(self.lo + other.lo, self.hi + other.hi)

    def __sub__(self, other):
        return outward(self.lo - other.hi, self.hi - other.lo)

    def __mul__(self, other):
        ends = [a * b for a in (self.lo, self.hi) for b in (other.lo, other.hi)]
        return outward(min(ends), max(ends))

    def __truediv__(self, other):
        if other.lo <= 0 <= other.hi:
            raise ZeroDivisionError("denominator interval includes zero")
        return self * outward(1 / other.hi, 1 / other.lo)


def outward(lo, hi):
    return Interval(Q(floor_q(lo * SCALE), SCALE), Q(ceil_q(hi * SCALE), SCALE))


def point(x):
    return Interval(Q(x), Q(x))


def atan_reciprocal(d, n=32):
    # Consecutive partial sums enclose atan(1/d) by the alternating series test.
    terms = [Q((-1)**k, (2*k + 1) * d**(2*k + 1)) for k in range(n + 1)]
    first = sum(terms[:-1])
    second = first + terms[-1]
    return outward(min(first, second), max(first, second))


# Machin's identity follows from the tangent addition formula.
PI = point(16) * atan_reciprocal(5) - point(4) * atan_reciprocal(239)


@lru_cache(maxsize=None)
def sin_cos_pi(turn):
    # The arguments in this certificate lie in [-pi, pi]. At the rational
    # midpoint Taylor's remainder after degree 46 is at most 4**47 / 47!.
    # Moving to the true argument costs at most its radius by the derivative bound.
    angle = PI * point(turn)
    mid = (angle.lo + angle.hi) / 2
    if abs(mid) > 4:
        raise ValueError("Taylor bound requires |mid| <= 4")
    error = Q(4**47, factorial(47)) + (angle.hi - angle.lo) / 2
    term = Q(1)
    sine = Q(0)
    cosine = Q(0)
    for k in range(47):
        if k % 2:
            sine += (-1)**((k - 1)//2) * term
        else:
            cosine += (-1)**(k//2) * term
        term = term * mid / (k + 1)
    return outward(sine - error, sine + error), outward(cosine - error, cosine + error)


def decimal_endpoint(n, digits):
    sign = "-" if n < 0 else ""
    whole, frac = divmod(abs(n), 10**digits)
    return f"{sign}{whole}.{frac:0{digits}d}"


def show(label, interval, digits=10):
    low = floor_q(interval.lo * 10**digits)
    high = ceil_q(interval.hi * 10**digits)
    print(f"{label} in [{decimal_endpoint(low, digits)}, {decimal_endpoint(high, digits)}]")


def verify(nodes, special, x, gap, epsilon, lower_bound):
    size = len(nodes)
    gaps = [right - left for left, right in zip(nodes, nodes[1:] + [nodes[0] + 1])]
    if min(gaps) != gap or sum(gaps) != 1:
        raise ArithmeticError("spacing verification failed")
    a = nodes[special]
    slope = point(0)
    product = point(1)
    for k, node in enumerate(nodes):
        if k == special:
            continue
        sine, cosine = sin_cos_pi(a - node)
        slope = slope + cosine / sine
        factor = sin_cos_pi(x - node)[0] / sine
        product = product * factor
    F = product * product
    sine, cosine = sin_cos_pi(x - a)
    bracket = cosine - slope * sine
    height = F * bracket * bracket
    print(f"size = {size}, a = {a}, x = {x}, min_gap = {gap}")
    show("gamma", slope)
    show("F", F)
    show("bracket", bracket)
    show("H", height)
    if height.lo <= lower_bound:
        raise ArithmeticError(f"strict obstruction bound H > {lower_bound} failed")

    limit = (size + 1) * gap
    first_r = ceil_q(gap / (limit - 1 - epsilon))
    if ((size + 1) * first_r - 1) * gap / first_r < 1 + epsilon:
        raise ArithmeticError("lift spacing verification failed")
    print(f"epsilon = {epsilon}, first replication factor = {first_r}")


def absolute(interval):
    if interval.lo > 0:
        return interval
    if interval.hi < 0:
        return Interval(-interval.hi, -interval.lo)
    raise ArithmeticError("nonzero sine factor not resolved")


def check_competitor(nodes):
    # All 142 positions lie on the grid of denominator 56700. Signed Fourier
    # cofactors alternate in cyclic order. Only three absolute weights are
    # needed to prove a strict decrease in TV.
    x, z, step = Q(32, 63), Q(533, 567), Q(1, 56700)
    partners = [t - step if k == 1 or 36 <= k <= 65 else t + step
                for k, t in enumerate(nodes)]
    support = sorted(nodes + partners + [x, z])
    if len(set(support)) != 142 or support[0] < 0 or support[-1] >= 1:
        raise ArithmeticError("invalid union of nodes")
    negative = set(support[::2])
    if (support.index(x) != 72 or support.index(z) != 133
            or negative - set(nodes) != {x, partners[1]} or nodes[1] in negative):
        raise ArithmeticError("alternating signs verification failed")

    def product_at(t):
        result = point(1)
        for v in support:
            if v != t:
                sine, _ = sin_cos_pi(t - v)
                result = result * (point(2) * absolute(sine))
        return result

    numerator = product_at(x)
    weight_a = numerator / product_at(nodes[1])
    weight_partner = numerator / product_at(partners[1])
    difference = weight_a - weight_partner
    show("w_a / w_x", weight_a, digits=8)
    show("w_partner / w_x", weight_partner, digits=8)
    show("(w_a - w_partner) / w_x", difference, digits=8)
    if difference.lo <= Q(26, 25):
        raise ArithmeticError("strict primal TV decrease failed")


if __name__ == "__main__":
    nodes70 = [Q(8*k + (k >= 1) + 6*(k >= 36), 567) for k in range(70)]
    verify(nodes70, 1, Q(32, 63), Q(8, 567), Q(1, 630), Q(11, 10))
    check_competitor(nodes70)

    # Second, smaller instance, with the two excess gaps split in ratio 1:5.
    gap40 = Q(2001, 82000)
    extra40 = 1 - 40 * gap40
    nodes40 = [k * gap40 + extra40 * ((k >= 1) + 5*(k >= 21)) / 6
               for k in range(40)]
    verify(nodes40, 1, (nodes40[20] + nodes40[21]) / 2, gap40, Q(1, 4000), Q(9, 8))
