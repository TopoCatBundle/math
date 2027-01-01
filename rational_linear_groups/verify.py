"""Integer checks for the order comparison in manuscript.tex (Python 3.9+).

Run python verify.py. No third-party packages or external data are needed.
The bounds use cross multiplication only. The reported maxima are exact.
"""

from fractions import Fraction
from math import factorial, isqrt, prod


def require(test, message):
    if not test:
        raise ArithmeticError(message)


def primes_up_to(limit):
    return [p for p in range(2, limit + 1)
            if all(p % k for k in range(2, isqrt(p) + 1))]


def valuation_factorial(n, p):
    v = 0
    while n:
        n //= p
        v += n
    return v


def mu(n, p):
    m = n // (p - 1)
    return m + valuation_factorial(m, p)


def saving(n, p):
    if p == 2:
        return n // 2
    if p in (3, 7, 11, 19):
        c = 6 if p == 3 else 4
        return (n // (p - 1) + c - 1) // c
    return 0


def excess(n, p):
    v = 0
    while n >= p - 1:
        v += n // (p - 1) - n // p
        n //= p
    return v


# Each row lists the primes giving competing determinant classes.
ROWS = {
    4: (3, 5), 12: (5, 13), 48: (13, 17), 60: (31, 61),
    72: (13, 37, 73), 84: (29, 43), 180: (61, 181),
}
C = {4: 3, 12: 5, 48: 13, 60: 31, 72: 73, 84: 29, 180: 61}


def check_rows(primes):
    for n, row in ROWS.items():
        classes = {}
        for p in row:
            k, rem = divmod(n, p - 1)
            require(p in primes and not rem and 0 < k < p, (n, p))
            expected = 1 if (n, p) == (4, 3) else k
            require(mu(n, p) - saving(n, p) == expected, (n, p, k))
            classes[p] = p if k % 2 else 1
        # All prime powers forcing a class different from the chosen
        # determinant class must be missing. Other classes cost more.
        c = min(prod(p for p in row if classes[p] != d)
                for d in set(classes.values()))
        require(c == C[n], (n, c))
    print("Discriminant rows verified:", C)


def check_constants(primes):
    small = [p for p in primes if 3 <= p <= 126]
    require(len(small) == 29, small)
    high = prod(p ** (99999 // (p - 1)**2 + 1) for p in small)
    low = 2**1800 * 3**300 * 7**150 * 11**90 * 19**50
    require(high < 2**76000 and low > 2**3204, "slope bounds")
    print("Binary lengths of the two products:", high.bit_length(),
          low.bit_length())
    margin = Fraction(89, 100) - Fraction(19, 25) - Fraction(9, 125)
    margin -= Fraction(29, 512)
    require(8192 * margin > 4 and 2 * 8192 <= 2**16, margin)
    require(7 * 11 * 19 < 8**4 and 127 * 3 < 2**9, "rounding")
    print("Large-dimension exponent margin:", margin)


def check_finite(primes):
    # This loop uses both the layer formula and Legendre's formula.
    exceptions = []
    peak = (Fraction(0), 0)
    count = 0
    for n in range(4, 8192, 2):
        e = 1
        for p in primes:
            if p > n + 1:
                break
            if p == 2:
                continue
            v = excess(n, p)
            require(v == mu(n, p) - valuation_factorial(n, p), (n, p))
            e *= p**v
        d = prod(p**saving(n, p) for p in (2, 3, 7, 11, 19))
        if 2 * e >= d:
            exceptions.append(n)
        c = C.get(n, 1)
        require(2 * e < c * d, ("comparison", n))
        peak = max(peak, (Fraction(2 * e, c * d), n))
        count += 1
        if n in ROWS or n == 112:
            m = prod(p**mu(n, p) for p in primes if p <= n + 1)
            require(m == 2**n * factorial(n) * e, ("Minkowski", n))
    require(exceptions == sorted(ROWS), exceptions)
    require(count == 4094 and peak[1] == 112, (count, peak))
    expected = Fraction(2520804530659608984375, 2582796371898469974016)
    require(peak[0] == expected < 1, peak)
    require(prod(p**(mu(2, p) - saving(2, p)) for p in [2, 3]) == 4, 2)
    print("Even dimensions from 4 through 8190:", count)
    print("Uncorrected exceptions:", exceptions)
    print("Maximum of 2E/(c_n D) at n =", peak[1], "is", peak[0])


if __name__ == "__main__":
    primes = primes_up_to(8191)
    check_rows(primes)
    check_constants(primes)
    check_finite(primes)
    print("All integer comparisons passed.")
