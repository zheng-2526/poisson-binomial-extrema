"""Check large indices with a separate interval evaluation.
Adaptive fixed-grid arithmetic, contracting intervals, Horner at y and
logs near one. This script changes the local enclosure scale and therefore
must run in its own interpreter.
"""

from pathlib import Path
import sys
from math import factorial

DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(DIR))
import enclosure as E
from enclosure import point, hull, Q, Box
import locator as base


def setgrid(bits):
    global W, ONE, J, dust
    W = bits
    E.SCALE = 1 << W
    ONE = point(1)
    J = 2
    while factorial(J) ** 2 < (1 << (W + 3)):
        J += 1
    dust = hull(0, Q(2, factorial(J) ** 2))


def kernel(n, y):
    assert y.inside("0", "1.001") and y.hi <= E.SCALE
    p = ONE
    g = point(0)
    for j in range(min(J, n) if n else J, 0, -1):
        # P_j = 1 + a_j y P_{j+1}. Track derivative simultaneously.
        m = n - j + 1 if n else 1
        v = n * j * j if n else j * j
        g, p = (p + y * g) * m / v, 1 + y * p * m / v
    return p + dust, g + dust


def station(n, d):
    x = n * (1 - d)
    t = ONE / n
    a = hull(".4", ".8")

    def pieces(a):
        b = (1 + t * a) / 2
        p = 1 - (1 - d) * b
        y = x * x * b * (1 - b) / d
        P, G = kernel(n, y)
        return b, p, P, d * P / (2 * p * G - t * d * P)

    im = pieces(a)[-1]
    assert a.lo < im.lo <= im.hi < a.hi
    # Continuity guarantees existence, [F] uniqueness identifies this root.
    for j in range(W // n.bit_length() + 5):
        if a.hi - a.lo < (1 << (n.bit_length() + 20)):
            break
        b, p, P, im = pieces(a)
        a = Box(max(a.lo, im.lo), min(a.hi, im.hi))
    else:
        raise ValueError("contraction precision", n)
    b, p, P, _ = pieces(a)
    return p, P, n * (1 - x * b * b / a) / d, j


def logpos(z):
    # x=z-1. Use the alternating power series with a two-sided
    # geometric tail bound, valid for both signs of x.
    x = z - 1
    m = W - x.absmax().bit_length()
    assert m >= 1
    L = (W + 3 + m - 1) // m
    h = point(0)
    for j in range(L, 0, -1):
        h = ONE / j - x * h
    # 2*|x|^(L+1) <= 2*(2^-m)^(L+1) < one grid unit.
    return h * x + Box(-1, 1)


def oracle(k, x):
    d = point(x)
    p, P, u, j = station(k, d)
    q, G, v, h = station(k + 1, d)
    val = (
        (k + 1) * q
        - k * p
        + logpos(d * G / (q * P))
        + k * logpos(k * p / ((k + 1) * q))
    )
    return val, v - u, max(j, h)


def precision(gap, side):
    a = gap if side else -gap
    assert a.lo > 0
    bits = W - a.hi.bit_length() + 1
    assert E.SCALE < (a.lo << bits) <= (a.hi << bits) < 2 * E.SCALE
    return bits


def matches(x, v, b):
    return (x - v).absmax() << b < E.SCALE


def endpoints(k):
    g = base.switches(k, 1)
    l, h = next(g)
    P = 2 / (h - l)
    assert P.denominator == 1
    r = k.bit_length()
    B = 2 * P.numerator.bit_length() + r + 6
    setgrid(B + 3 * r + 100)
    x = (l + h) / 2
    gap, u, _ = oracle(k, x)
    v, w = base.evaluate(k, x, B)
    assert matches(v, gap, B + 3) and matches(w, u, B + 3)
    new = next(g)
    bits = []
    for i, z in enumerate(new):
        val, _, nsteps = oracle(k, z)
        bits.append(precision(val, i))
        assert base.locate(z, 1) == k + i
        assert (
            base.locate(base.Isolated([0, z.denominator, -z.numerator], 0, 1), 1)
            == k + i
        )
    if k == 10**20:
        assert bits == [1154, 1154]
    if k == 2**131 - 1:
        assert bits == [2251, 2251]
    print(
        "k, B, scale, Horner degree, last iterations, gap bits",
        k,
        B,
        W,
        J,
        nsteps,
        bits,
        flush=True,
    )


def tests():
    count = 0
    for b in (8, 66, 173, 544):
        setgrid(b + 136)
        for n in (0, 2, 18, 4095, 4096, 4097, (1 << 61) - 1, 1 << 61, (1 << 1103) + 3):
            for y in (
                Q(1, 128),
                Q(1),
                Q(1, 128) + Q(1, 1 << 8100),
                1 - Q(1, 1 << 8100),
                Q(1, 3),
                Q(17, 22),
            ):
                vals = base.lag(n, y, b)
                refs = kernel(n, point(y))
                assert all(matches(x, v, b) for x, v in zip(vals, refs))
                count += 1
    print(
        "Laguerre value/derivative checks including 8100-bit arguments",
        count,
        flush=True,
    )
    count = 0
    for b in [8, 321, 4050, 4068, 4097]:
        setgrid(b + 112)
        for n in (4095, 4096, 8192):
            y = Q(59, 97)
            refs = kernel(n, point(y))
            vals = base.lag(n, y, b)
            assert all(matches(x, v, b) for x, v in zip(vals, refs))
            count += 1
    print("long / short branch crossover pairs", count, flush=True)


def two_steps(k):
    pair = base.switches(k, 2)
    l, h = next(pair)
    q = 2 / (h - l)
    assert q.denominator == 1
    r = k.bit_length()
    for j in range(2):
        B = 2 * q.numerator.bit_length() + 2 * r + 6
        setgrid(B + 4 * r + 160)
        x = (l + h) / 2
        y, u, _ = oracle(k, x)
        v, w = base.evaluate(k, x, B)
        assert matches(v, y, B + 3) and matches(w, u, B + 3)
        q = (q * k) ** 2
        l, h = next(pair)
        assert q * (h - l) == 2
        gaps = [oracle(k, d)[0] for d in (l, h)]
        bits = [precision(v, i) for i, v in enumerate(gaps)]
        c = oracle(k, (l + h) / 2)[0]
        if j == 0:
            assert h - l < Q(1, (1 << 21) * k**18)
        if k == 8191 and j == 1:
            assert c.lo > 0
        else:
            assert c.hi < 0
        assert base.locate(l) == k and base.locate(h) == k + 1
        print(k, j + 1, B, bits, "left" if c.hi < 0 else "right", flush=True)


if __name__ == "__main__":
    tests()
    for k in (10**20, 2**131 - 1):
        endpoints(k)
    print(
        "Mode 2. Index, step, bits requested, gap bits at the two endpoints, center side"
    )
    for k in (8191, 10**20):
        two_steps(k)
    print("PASS")
