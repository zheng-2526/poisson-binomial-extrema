"""Seed and correction budgets, first-step sides, exact winner comparisons."""

import sys
from pathlib import Path
from decimal import localcontext

sys.path.insert(0, str(Path(__file__).resolve().parent))
from finite import isolate, zbox, Q, point, SCALE
from coefficients import rows
import locator as base
from locator import BETA, coefficients as coeff, Isolated as I


def seed_error(z, d, k):
    q = 2 * z - 1
    ar = rows()
    c = sum(
        v * (q**j if j >= 0 else 1 / q ** (-j)) / k**i for (i, j), v in ar.t.items()
    )
    w = (z / (1 - d) - k - c) * k**6
    print("rho_k for k", k, "x10^19", w.digits(19))
    assert w.inside(".012799", ".012800")


def arithmetic():
    e = Q(1, 2048)
    assert Q(".79") * Q(".000526") * (3 / Q("2.97")) ** 2 < Q(".000425")
    assert Q(".000425") + 4 * Q(1, 1 << 40) < e
    assert Q(".6") + 8 * e + Q(4, 1 << 15) + (4 + 1 + Q("2.155") * 4 * 4 * e) / 64 < 1
    assert Q(".43") + 8 * e + Q(4, 1 << 18) + (4 + 1 + Q("2.155") * 4 * 4 * e) / 64 < Q(
        ".52"
    )
    assert Q("1.6") + 4 * Q(".43") + Q(".4") * (6 * Q(".43") ** 2 + Q("2.14")) < 5
    assert Q("1.28") * Q(15, 19) - Q(".5") > Q(".5")

    def budget(f, w):
        eps = Q(1, 1 << w)
        return (Q("2.5") * f * f + (2 + 32 * f) * eps) / Q(".49") + eps

    assert budget(Q(".1"), 20) < Q(1, 16)
    assert budget(Q(1, 16), 18) < Q(8, 256)
    t = 24
    alo = Q(".789") * 2048 * (Q(".012799") - Q(1, 80)) - Q(1, 1 << 27)
    ahi = Q(".790") * 2048 * (Q(".013026") - Q(1, 80)) * (
        (t + 1) / (t + Q(".97"))
    ) ** 2 + Q(1, 1 << 27)
    assert Q(".48") < alo < ahi < Q(".87")
    print(
        "seed absolute error normalized x10^9",
        (alo * 10**9) // 1,
        -((-ahi * 10**9) // 1),
    )
    # Mode 1 uses the stronger 2^(-B)/8 bound proved for evaluate().
    assert Q(".31") - e * e / 64 > Q(".30")
    assert (1 + Q("1.01") * e) / (8 * Q(".30")) < Q(".42")
    assert Q("1.01") + Q(".42") * e / 64 < 2
    assert Q("2.154") * (Q(10, 3) + Q(25, 9) * e) < 8
    error = (
        (Q(".42") + Q(".5") + 4 * Q("2.155") * Q(".42") * e) / 64
        + Q(4, 1 << 15)
        + 8 * e / t**5
    )
    assert error < Q(".015")
    a = Q(".098") * Q(".48") ** 2 - error
    b = (Q(".099") + Q(".226") / t) * Q(".87") ** 2 + error
    print(
        "first actual absolute error band x10^9", (a * 10**9) // 1, -((-b * 10**9) // 1)
    )
    assert Q(".007") < a < b < Q(".10")
    # Bounds for mode 2 beta update.
    q0, q1 = Q(".56"), Q(".60")
    z0 = Q(".78")
    deriv = sum(
        Q(abs(v), 4608)
        * (
            2 * abs(i - 4) * max(q0 ** (i - 5), q1 ** (i - 5)) / z0
            + max(q0 ** (i - 4), q1 ** (i - 4)) / (z0 * z0)
        )
        for i, v in enumerate(BETA)
    )
    assert deriv < 4 and Q(2 + 64, 1 << 25) < Q(1, 1 << 18)
    assert 1 + 1 / (24 * z0 * z0) < 2
    err_beta = Q(".43") + 8 * e + Q(4, 1 << 18) + (4 + 1 + Q("2.155") * 4 * 4 * e) / 64
    assert err_beta < Q(".52")
    err2 = error - Q(4, 1 << 15) - 8 * e / t**5 + Q(4, 1 << 18) + 8 * e / t**4
    assert Q(".17") * Q(".48") ** 2 - err2 > Q(".024")
    assert Q(".226") * Q(".87") ** 2 + err2 < Q(".19")
    print("mode 2 beta derivative upper bound x10^6", -((-deriv * 10**6) // 1))
    print("mode 2 normalized step budget x10^6", -((-err_beta * 10**6) // 1))


def product(p, q):
    r = [0] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            r[i + j] += a * b
    return r


def neighbor_root(x):
    # (X-x)(X-(x+3e))^2(X-(x-3e))^2 with 0 prefix and negated sign.
    u, v = x.numerator, x.denominator
    D = 1 << 1009
    a = [v * D, -u * D - 3 * v]
    b = [v * D, -u * D + 3 * v]
    p = product(a, b)
    c = product([-v, u], product(p, p))
    return I([0, 0] + c, x - Q(1, D), x + Q(1, D))


def cases(x, i):
    u, v = x.numerator, x.denominator
    assert 1 < u < v - 1
    s = 1 if i else -1
    # Irrational sqrt(u^2 +/-1)/v, and external repeated root at -1.
    coeff = product([v * v, 0, -(u * u + s)], [1, 2, 1])
    yield x
    yield I([0, -v, u], 0, 1)
    yield neighbor_root(x)
    yield I([0, 0] + coeff, 0, 1)
    # Irrational cube root outside the tested endpoint in the desired direction.
    yield I([v**3, 0, 0, -(u**3 + s)], 0, 1)


def promised_inputs():
    count = steps = deep = exact = 0
    for k in [1, 2, 3, 6, 7, 9, 10, 11, 16, 24]:
        for mode in (1, 2):
            d = isolate(k)
            it = base.switches(k, mode)
            for j in range(5):
                u, v = next(it)
                if (v - u) < Q(1, 1 << 305):
                    break
                assert point(u).hi < d.lo <= d.hi < point(v).lo
                for i, x in enumerate((u, v)):
                    for value in cases(x, i):
                        trace = []
                        got = base.locate(value, mode, trace)
                        assert got == k + i
                        assert len(trace) - 1 == j and trace[-1] == (k, u, v), (
                            k,
                            j,
                            i,
                            len(trace),
                        )
                        count += 1
                        steps += j
                        deep = max(deep, j)
                        if isinstance(value, I) and value.cmp(x) == 0:
                            exact += 1
            a, b = base.bracket(k, 150, mode)
            assert point(a).hi < d.lo <= d.hi < point(b).lo and b - a <= Q(1, 1 << 150)
            # Two exact dyadic witnesses inside the final signed gap.
            for i, y in enumerate([Q(d.lo, SCALE), Q(d.hi, SCALE)]):
                trace = []
                assert base.locate(y, mode, trace) == k + i
                for n, l, h in trace:
                    assert n == k and h > Q(d.lo, SCALE) and l < Q(d.hi, SCALE)
                count += 1
                steps += len(trace) - 1
                deep = max(deep, len(trace) - 1)
    print(
        "promised inputs",
        count,
        "updates",
        steps,
        "deepest",
        deep,
        "algebraic endpoint equalities",
        exact,
    )
    assert base.locate(I([0, 5, -3], 0, 1)) == base.locate(Q(3, 5)) == 1
    bad = I(product([10, -9], product([5, -3], [5, -3])), 0, 1)
    assert base.locate(bad) == 1 and base.locate(Q(9, 10)) == 7
    print(
        "outside promise: one simple root and one extra double root, returns 1, simple root would yield 7"
    )
    # Valid endpoints 0 and 1; invalid same-sign and root endpoint.
    invalid = [([1, -1], 0, 1), ([1, 0], 0, 1), ([1, 2, 1], 0, 1)]
    for f, l, h in invalid:
        try:
            I(f, l, h)
        except ArithmeticError:
            pass
        else:
            raise ValueError(f)
    print("three endpoint checks fail as intended")
    print("PASS: endpoint and input tests.")


def main():
    arithmetic()
    z = zbox()
    a, b = coeff(z)
    assert b.inside("-.099", "-.098")
    print("a beta x10^24", a.digits(24), b.digits(24))
    print("k | signed first center errors x10^12 after scaling by k*P^2 and k^2*P^2")
    for k in range(1, 25):
        d = isolate(k)
        if k == 24:
            seed_error(z, d, k)
        x, P = base.seed(k)
        g = base.switches(k, 1)
        h = base.switches(k, 2)
        assert next(g) == next(h) == (x - Q(1, P), x + Q(1, P))
        u, v = next(g)
        r, t = next(h)
        assert (v - u) * k * P * P == 2 and (t - r) * k * k * P * P == 2
        assert t - r < Q(1, (1 << 21) * k**18)
        assert point(u).hi < d.lo <= d.hi < point(v).lo
        assert point(r).hi < d.lo <= d.hi < point(t).lo
        orig = ((u + v) / 2 - d) * k * P * P
        new = ((r + t) / 2 - d) * k * k * P * P
        assert orig.lo > 0 if k in (10, 11) else orig.hi < 0, k
        assert new.lo > 0 if k in (1, 9) else new.hi < 0, k
        if k >= 24:
            assert orig.inside("-.10", "-.007"), (k, orig)
            assert new.inside("-.19", "-.024"), (k, new)
        print(k, orig, new)
    print(
        "Mode 1 centers on the right only for k=10,11 in prefix, mode 2 centers only for k=1,9."
    )
    promised_inputs()
    print("PASS")


if __name__ == "__main__":
    with localcontext() as ctx:
        ctx.prec = 155
        main()
