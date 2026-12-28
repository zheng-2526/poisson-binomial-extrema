"""Rigorous primitives for the fixed-deficit selector. Python 3.10+.

lag(n,y,b) approximates P_n and its derivative in absolute radius 2^-b.
n=0 denotes the limiting Bessel series. logq(x,b) has the same radius.
Exact integer leaves and balanced products. No numerical libraries.
"""

from fractions import Fraction as Q


def check(ok, msg="check failed"):
    if not ok:
        raise ArithmeticError(msg)


def ceildiv(a, b):
    return -((-a) // b)


def near(a, b):
    """Nearest integer to a/b. Ties go up."""
    return (2 * a + b) // (2 * b)


def grid(x, b):
    return Q(near(x.numerator << b, x.denominator), 1 << b)


def _plain(n, y, w):
    """Small parameter and short argument. Return rounded 2^w-scaled pair."""
    # The ratio from j-1 to j is (N-c(j-1))y/(N j^2).
    N, c = (n, 1) if n else (1, 0)
    a, b = y.numerator, y.denominator

    def product(l, h):
        # product, sum of prefixes, index-weighted sum, common denominator
        if h == l + 1:
            p = (N - c * (l - 1)) * a
            return p, p, l * p, N * l * l * b
        m = (l + h) // 2
        p, x, z, d = product(l, m)
        q, u, v, e = product(m, h)
        return p * q, x * e + p * u, z * e + p * v, d * e

    j = 2
    while j * ((j // 2).bit_length() - 1) < w + 6:
        j *= 2
    if n:
        j = min(n, j)
    _, x, z, d = product(1, j + 1)
    return near((x + d) << w, d), near((z * b) << w, d * a)


def _cat(left, right):
    """Compose block maps (u,s) -> (M u, s+B u). Common denominators."""
    a, d = left
    b, e = right
    k = len(a) - 2
    if k == 2:
        (p, q), (r, s) = a[:2]
        u = [(x * p + y * r, x * q + y * s) for x, y in b]
    else:
        cols = tuple(zip(*a[:k]))
        u = [
            tuple(x * p + y * q + z * r + w * s for p, q, r, s in cols)
            for x, y, z, w in b
        ]
    for i in (-1, -2):
        u[i] = tuple(x + y * e for x, y in zip(u[i], a[i]))
    return u, d * e


def _tree(step, l, h):
    if h == l + 1:
        return step(l)
    m = (l + h) // 2
    return _cat(_tree(step, l, m), _tree(step, m, h))


def _apply(pair, rows, d, shift=0):
    x, y = pair
    return tuple(near(u[0] * x + u[1] * y, d << shift) for u in rows[-2:])


def _norm(rows):
    return max(abs(u[0]) + abs(u[1]) for u in rows[-2:])


def _tricomi(n, y, w):
    """Tricomi 2 with h=0. Only an initial dyadic prefix y is used here."""
    r = n.bit_length()
    a, b = y.numerator, y.denominator

    # For j>=1 omitted pair <=6*n^(-(j+1)/2)/j!.
    def enough(j):
        return (j + 1) * (r - 1) + j * max(0, (j // 2).bit_length() - 1) >= 2 * (w + 6)

    lo, hi = 0, ceildiv(2 * (w + 6), r - 1)
    while hi - lo > 1:
        k = (lo + hi) // 2
        if enough(k):
            hi = k
        else:
            lo = k

    def step(j):
        m = n * (j + 1)
        d = m * b
        # A_j H_j, A_j H_{j-1}, A_{j-1} H_j, A_{j-1} H_{j-1}.
        return [
            (j * j * b, -j * a, j * b, -a),
            (-j * b, 0, -b, 0),
            (-j * d, m * a, 0, 0),
            (d, 0, 0, 0),
            (d, 0, 0, 0),
            (0, d, 0, 0),
        ], d

    rows, d = _tree(step, 0, hi + 1)
    # H_j forward recurrence can amplify perturbations. Measure the exact
    # final map on H_0 and H'_0 before asking for the Bessel precision.
    l = _norm(rows)
    guard = max(0, l.bit_length() - d.bit_length()) + 6
    check(32 * l <= d << guard, "guard")
    base = _scaled(0, y, w + guard)
    return _apply(base, rows, d, guard)


def _advance(n, a, h, w, c):
    """Taylor map at a. c bounds h <= 2^-c."""
    N, u = (n, 1) if n else (1, 0)
    p, q = a.numerator, a.denominator
    s, v = h.numerator, h.denominator

    def step(j):
        # state = (a_j h^j, a_{j+1} h^j)
        f = p * N * (j + 1) * (j + 2)
        d = v * f
        return [
            (0, s * f),
            (s * q * (N - u * j), -s * (j + 1) * (N * q * (j + 1) + u * p)),
            (d, 0),
            (0, (j + 1) * d),
        ], d

    rows, d = _tree(step, 0, ceildiv(w + 6, c))
    check(_norm(rows) <= 2 * d, "Taylor growth")
    return rows, d


def _scaled(n, y, bits):
    """Integer pair scaled by 2^bits with error <1 in each integer."""
    check((n == 0 or n >= 2) and Q(1, 128) <= y <= 1 and bits >= 8, "kernel domain")
    ell = bits + 8
    w = ell + ell.bit_length() + 3
    r = n.bit_length()
    c = min(ell, max(12, r))
    u = (y.numerator << ell) // y.denominator
    a = Q(u >> (ell - c), 1 << c)
    if r <= max(12, w.bit_length()):
        pair = _plain(n, a, w)
    else:
        pair = _tricomi(n, a, w)
    while c < ell:
        k = min(ell, 2 * c)
        z = Q(u >> (ell - k), 1 << k)
        if z > a:
            rows, d = _advance(n, a, z - a, w, c)
            pair = _apply(pair, rows, d)
        c, a = k, z
    return tuple(near(v, 1 << (w - bits)) for v in pair)


def lag(n, y, bits):
    """P_n(y), P'_n(y), each to absolute error <2^-bits."""
    return tuple(Q(v, 1 << bits) for v in _scaled(n, Q(y), bits))


def _step_log(x, z, w, c):
    v = (z - x) / (z + x)
    if not v:
        return 0
    p, q = v.numerator, v.denominator
    a, b = p * p, q * q

    def product(l, h):
        # u_j=v^(2j)/(2j+1). Sum terms from u_l through u_{h-1}, relative to u_l.
        if h == l + 1:
            d = b * (2 * l + 3)
            return a * (2 * l + 1), d, d
        m = (l + h) // 2
        f, u, d = product(l, m)
        g, y, e = product(m, h)
        return f * g, u * e + f * y, d * e

    _, s, d = product(0, ceildiv(w + 6, 2 * c))
    return near((2 * p * s) << w, q * d)


def logq(x, bits):
    """Natural log on [1/2,2] to absolute error <2^-bits."""
    x = Q(x)
    check(Q(1, 2) <= x <= 2 and bits >= 8, "log domain")
    ell = bits + 8
    w = ell + ell.bit_length() + 3
    v = (x.numerator << ell) // x.denominator
    c = 8
    a = Q(v >> (ell - c), 1 << c)
    s = _step_log(Q(1), a, w, 1)
    while c < ell:
        k = min(ell, 2 * c)
        z = Q(v >> (ell - k), 1 << k)
        s += _step_log(a, z, w, c)
        a, c = z, k
    return Q(near(s, 1 << (w - bits)), 1 << bits)
