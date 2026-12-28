"""Certified inverse selection for the fixed-deficit Poisson-binomial ratio.

Call locate(Fraction(...)) or locate(Isolated(poly,lo,hi)). Dense integer
coefficients are in descending order. Input promise for Isolated:
the open interval contains exactly one real root in total, of multiplicity
one. The selector checks signs at the endpoints and assumes isolation.
Set mode=1 for the first correction or mode=2 (default) for both terms.
Use bracket(k,bits) to request a certified enclosure of transition d_k.
"""

from fractions import Fraction as Q

if __name__ == "__main__":
    import sys
    from pathlib import Path

    sys.path.insert(0, str(Path(__file__).resolve().parent))
from functools import lru_cache
from kernels import check, lag, grid, logq, ceildiv


def sign(x):
    return int(x > 0) - int(x < 0)


def poly_sign(coeff, x):
    """Exact divide-and-conquer substitution. Preserve leading zeros."""
    u, v = x.numerator, x.denominator

    def segment(i, j):
        # data for length m: numerator at denominator v^(m-1), u^m, v^m
        if j == i + 1:
            return coeff[i], u, v
        h = (i + j) // 2
        a, b, c = segment(i, h)
        d, e, f = segment(h, j)
        return a * e + d * c, b * e, c * f

    return sign(segment(0, len(coeff))[0])


class Isolated:
    def __init__(self, poly, lo, hi):
        self.poly = tuple(poly)
        check(
            len(self.poly) >= 2 and all(type(c) is int for c in self.poly),
            "coefficients",
        )
        self.a, self.b = Q(lo), Q(hi)
        check(0 <= self.a < self.b <= 1, "root bounds")
        self.left = poly_sign(self.poly, self.a)
        check(self.left * poly_sign(self.poly, self.b) == -1, "endpoint signs")

    def _inner(self, x):
        return self.left * poly_sign(self.poly, x)

    def cmp(self, x):
        if x <= self.a:
            return 1
        if x >= self.b:
            return -1
        return self._inner(x)

    def box(self, bits):
        # All interior grid points strictly between these indices belong
        # to the given open isolating interval.
        W = 1 << bits
        a = (self.a.numerator * W) // self.a.denominator
        b = ceildiv(self.b.numerator * W, self.b.denominator)
        while b - a > 1:
            j = (a + b) // 2
            x = Q(j, W)
            v = self._inner(x)
            if v == 0:
                return x, x
            if v > 0:
                a = j
            else:
                b = j
        return Q(a, W), Q(b, W)


class Rational:
    def __init__(self, d):
        check(isinstance(d, Q) and 0 < d < 1, "use a Fraction strictly between 0 and 1")
        self.d = d

    def cmp(self, x):
        return sign(self.d - x)

    def box(self, bits):
        return self.d, self.d


@lru_cache(maxsize=12)
def bessel_root(bits):
    """The positive zero z of V, within 2^-bits."""
    check(bits >= 8, "Bessel precision")
    # The first 20 places are certified by finite.py.
    a = Q(78997842134356795815, 10**20)
    t = 65
    while t < bits:
        w = 2 * t + 8
        f, g = lag(0, a * a / 4, w)
        I1 = a * g / 2
        v = (Q(1, 2) - a) * f + a * I1
        u = (a - 1) * f + (Q(1, 2) - a) * I1
        check(u < Q(-19, 100), "Bessel derivative")
        a = grid(a - v / u, w)
        t = 2 * t - 6
    return a


def candidate(d):
    """d>3/5. Find a valid lower member of the two-candidate pair."""
    bits = 16
    while True:
        a, b = d.box(bits)
        if b < 1:
            z, eps = bessel_root(bits), Q(1, 1 << bits)
            l = (z - eps) * (1 / (1 - a) - Q(1, 2)) - Q(7, 12)
            u = (z + eps) * (1 / (1 - b) - Q(1, 2)) - Q(7, 12)
            if u - l <= Q(1, 2):
                return max(1, (l + u + 1) // 2)
        bits *= 2


# Exact Laurent forms in 2z-1. Rows = least exponent, denominator,
# consecutive coefficients in ascending order. See [T], Eq. (11). Rechecked by coefficients.py.
ROWS = (
    (0, 12, (10, 3)),
    (-2, 1152, (9, 18, -29, -28, 30)),
    (-3, 207360, (540, 945, 270, 2903, -20, -3110)),
    (
        -5,
        39813120,
        (4860, 66015, 90990, -82890, -286200, -591697, 78706, 329932, 68244, -9288),
    ),
    (
        -6,
        3344302080,
        (
            340200,
            2661120,
            1594215,
            -6552882,
            -4705722,
            13069728,
            38175119,
            -8096942,
            -16140572,
            -8130024,
            1340640,
        ),
    ),
    (
        -8,
        4815794995200,
        (
            16074450,
            495246150,
            2437547175,
            961717050,
            -5693017365,
            -5298195420,
            -2144909025,
            -12977781390,
            -37642210421,
            11104292706,
            19952071170,
            10708444800,
            -1133064800,
            -283329240,
            17982000,
        ),
    ),
)


def seed(k):
    """Transition center x. Return x and P with |d_k-x| < 1/P."""
    check(type(k) is int and k >= 1, "positive index")
    if k == 1:
        return Q(618076558848248186647753, 10**24), 1 << 72
    h = 8 * (k + 1).bit_length() + 40
    z = grid(bessel_root(h + 1), h)
    u = 2 * z - 1
    c = Q(1, 80 * k**6)
    for j, (i, d, a) in enumerate(ROWS):
        f = Q(0)
        for b in reversed(a):
            f = f * u + b
        c += u**i * f / (d * k**j)
    return grid(1 - z / (k + c), h), 2048 * k**6 * (k + 1) ** 2


def stationary(n, d, bits):
    """Solve for b=(1-p)/(1-d), in the comparison region."""
    D, t = 1 - d, Q(1, n)
    x = n * D
    check(n >= 2 and Q(1, 2) <= x <= Q(4, 5) and d >= Q(3, 5), "stationary range")
    b = Q(3, 5)
    level = 0
    while level < bits:
        w = 20 if not level else 2 * level + 10
        j, p = 2 * b - 1, 1 - b * D
        y = x * x * b * (1 - b) / d
        f, g = lag(n, y, w)
        r = g / f
        ry = (1 - (1 + t * y) * r) / y - r * r
        S = j * p * r - b * t * d
        B = (2 * p - j * D) * r - j * j * p * x * x * ry / d - t * d
        check(B > Q(49, 100), "stationary derivative")
        b = min(Q(7, 10), max(Q(1, 2), grid(b - S / B, w)))
        level = 4 if not level else 2 * level - 3
    return b


def evaluate(k, d, bits):
    """Adjacent log gap and derivative, each within 2^-bits. d exact here."""
    N = k + 1
    D = 1 - d
    if k == 1:
        check(Q(3, 5) <= d <= Q(5, 8), "first transition region")
    else:
        check(Q(1, 2) <= k * D and N * D <= Q(4, 5) and D <= Q(27, 100), "slope region")
    w = bits + N.bit_length() + 8

    def term(n):
        if n == 1:
            return d, Q(1)
        b = stationary(n, d, w)
        p = 1 - b * D
        y = (n * D) ** 2 * b * (1 - b) / d
        P, U = lag(n, y, w)
        return (
            n * (p + logq(d / p, w)) + logq(P, w),
            n / d - n * n * p * (1 - p) * U / (d * d * P),
        )

    a, b = term(k)
    c, e = term(N)
    return c - a - k * logq(Q(N, k), w), e - b


BETA = (-27, 18, 126, -72, -547, -254, 496, 324)


def coefficients(z):
    """a(z), beta(z). Works on positive rational or interval inputs near z."""
    q = 2 * z - 1
    f = 0
    for c in reversed(BETA):
        f = f * q + c
    return z + Q(5, 12) - 1 / (24 * z), f / (4608 * z * q**4)


def switches(k, mode=2):
    """Yield open rational enclosures of d_k, starting with the seed."""
    check(type(mode) is int and mode in (1, 2), "mode")
    x, P = seed(k)
    r = k.bit_length()
    A = None
    while True:
        e = Q(1, P)
        yield x - e, x + e
        if A is None:
            z = bessel_root(r + 16 if mode == 1 else 2 * r + 25)
            a, beta = coefficients(z)
            A = k + a + (beta / k if mode == 2 else 0)
        B = 2 * P.bit_length() + mode * r + 6
        f, g = evaluate(k, x, B)
        check(g > Q(3, 10), "gap derivative")
        u = f / g
        x = grid(x - u - A * u * u, B)
        P = k**mode * P * P


def bracket(k, bits, mode=2):
    """Enclose d_k by an interval of width <=2^-bits."""
    check(type(bits) is int and bits >= 1, "positive precision")
    for l, u in switches(k, mode):
        if u - l <= Q(1, 1 << bits):
            return l, u


def locate(value, mode=2, trace=None):
    """Return the index (implicit optimizer). Optional trace is a list."""
    check(type(mode) is int and mode in (1, 2), "mode")
    d = value if isinstance(value, Isolated) else Rational(value)
    if d.cmp(Q(3, 5)) <= 0:
        return 1
    k = candidate(d)
    for l, u in switches(k, mode):
        if trace is not None:
            trace.append((k, l, u))
        if d.cmp(l) <= 0:
            return k
        if d.cmp(u) >= 0:
            return k + 1


if __name__ == "__main__":
    for name, d, want in [
        ("3/5", Q(3, 5), 1),
        ("irrational", Isolated([2, 0, -1], 0, 1), 2),
        ("leading zeros", Isolated([0, 0, 5, -3], 0, 1), 1),
        ("outside double root", Isolated([10, -29, 28, -9], Q(4, 5), Q(19, 20)), 7),
        ("99/100", Q(99, 100), 79),
        ("1-10^-20", 1 - Q(1, 10**20), 78997842134356795815),
        ("early left", Q(736566450506701855541565, 10**24), 2),
        ("early right", Q(736566450506701855541566, 10**24), 3),
    ]:
        trace = []
        got = locate(d, trace=trace)
        check(got == want, (name, got))
        print(name, "winner", got, "corrections", max(0, len(trace) - 1))
    print("PASS")
