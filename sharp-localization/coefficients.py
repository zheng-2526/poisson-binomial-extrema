"""Exact displacement, slope, curvature and correction coefficients."""

import sys
from pathlib import Path
from decimal import localcontext

sys.path.insert(0, str(Path(__file__).resolve().parent))
from fractions import Fraction as Q
from math import lcm
from locator import ROWS, BETA
from finite import zbox

ORDER = 7


class J:
    """Sparse Q[s,q,q^-1] modulo s^(ORDER+1)."""

    def __init__(self, x=0):
        if isinstance(x, dict):
            self.t = {key: v for key, v in x.items() if v and key[0] <= ORDER}
        else:
            self.t = {(0, 0): Q(x)} if x else {}
        assert all(k >= 0 and type(c) is Q for (k, l), c in self.t.items())

    def __bool__(self):
        return bool(self.t)

    def __neg__(self):
        return J({k: -v for k, v in self.t.items()})

    def __add__(self, y):
        if type(y) is not J:
            y = J(y)
        d = self.t.copy()
        for k, v in y.t.items():
            d[k] = d.get(k, 0) + v
        return J(d)

    __radd__ = __add__

    def __sub__(self, y):
        return self + (-y)

    def __rsub__(self, y):
        return y + (-self)

    def __mul__(self, y):
        if type(y) is not J:
            y = J(y)
        d = {}
        for (i, l), a in self.t.items():
            for (j, m), b in y.t.items():
                if i + j > ORDER:
                    continue
                k = i + j, l + m
                d[k] = d.get(k, 0) + a * b
        return J(d)

    __rmul__ = __mul__

    def __getitem__(self, i):
        return J({(0, m): x for (j, m), x in self.t.items() if i == j})

    def __truediv__(self, y):
        if type(y) is not J:
            y = J(y)
        assert len(y[0].t) == 1, y[0].t
        (((_, e), v),) = y[0].t.items()
        a = self
        d = {}
        for i in range(ORDER + 1):
            w = J({(i, m - e): c / v for (j, m), c in a.t.items() if i == j})
            d.update(w.t)
            if w:
                a -= w * y
        assert not a
        return J(d)

    def __rtruediv__(self, y):
        return J(y) / self

    def form(self):
        assert self and self.t == self[0].t
        p = min(l for i, l in self.t)
        q = max(l for i, l in self.t)
        h = lcm(*(x.denominator for x in self.t.values()))
        return p, h, tuple(int(h * self.t.get((0, l), 0)) for l in range(p, q + 1))

    def bounds(self, digits=16):
        zl = Q(7899784213435679581566396181450918710936, 10**40)
        zr = zl + Q(1, 10**40)
        A = 2 * zl - 1
        B = 2 * zr - 1
        pairs = [(x * A**m, x * B**m) for (j, m), x in self.t.items()]
        u = sum(min(p) for p in pairs) * 10**digits
        v = sum(max(p) for p in pairs) * 10**digits
        return (u // 1, -((-v) // 1))


s = J({(1, 0): Q(1)})
q = J({(0, 1): Q(1)})
z = (1 + q) / 2
Y = z * z / 4


def pairs(limit):
    """Theta^2 P + t*y*Theta P - y*P = 0, Theta=y*d/dy.
    [t^m]P = A_m P_0 + B_m Theta(P_0), A_m(0)=0 if m>0.
    Solve the triangular system in descending powers of y.
    """
    terms = [({0: Q(1)}, {})]
    for m in range(1, limit + 1):
        a, b = terms[-1]
        A, B = {}, {}
        for j in range(m, 0, -1):
            A[j] = (
                -a.get(j - 1, Q(0)) - (j - 1) * b.get(j - 1, 0) - j * j * B.get(j, 0)
            ) / (2 * j)
            B[j - 1] = (-(j - 1) * a.get(j - 1, 0) - b.get(j - 2, 0) - j * j * A[j]) / (
                2 * j - 1
            )
        for j in range(m + 2):
            assert not (
                j * j * A.get(j, 0)
                + (2 * j - 1) * B.get(j - 1, 0)
                + (j - 1) * a.get(j - 1, 0)
                + b.get(j - 2, 0)
            )
            assert not (
                2 * j * A.get(j, 0)
                + j * j * B.get(j, 0)
                + a.get(j - 1, 0)
                + (j - 1) * b.get(j - 1, 0)
            )
        terms.append((A, B))
    return terms


def pol(D):
    r = J(0)
    for j in range(max(D, default=-1), -1, -1):
        r = r * Y + D.get(j, 0)
    return r


def table():
    """u=y/Y-1.  Apply (Theta-r)/(r+1) to increase derivative order.
    f(t,u) = P(t,Y(1+u))/P(0,Y)."""
    M = ORDER + 2
    data = {}
    for i, (A, B) in enumerate(pairs(ORDER)):
        for r in range(M - i + 1):
            data[i, r] = pol(A) + q * pol(B) / 4
            A, B = (
                {
                    j: Q((j - r) * A.get(j, 0) + B.get(j - 1, 0), r + 1)
                    for j in range(M + 2)
                },
                {
                    j: Q((j - r) * B.get(j, 0) + A.get(j, 0), r + 1)
                    for j in range(M + 2)
                },
            )
    return data


F = table()


def P(t, u):
    assert not t[0] and not u[0]
    f = g = h = J()
    for i in range(ORDER, -1, -1):
        a = b = c = J()
        for r in range(ORDER - i, -1, -1):
            a = a * u + F[i, r]
            b = b * u + (r + 1) * F[i, r + 1]
            c = c * u + (r + 1) * (r + 2) * F[i, r + 2]
        f = f * t + a
        g = g * t + b
        h = h * t + c
    return f, g, h


def ell(y):
    assert not y[0]
    a = J()
    for j in range(ORDER + 1, 0, -1):
        a = a * y + Q(1, j)
    return a


def branch(t, r):
    # r=x/z. xi = (2b-1)/(Y*t).  Envelope derivative at stationarity
    # z U = (z-4 r b^2/xi)/d, z^2 V = -d(zU)/dr.
    D = z * t * r
    d = 1 - D

    def pieces(xi):
        b = (1 + t * Y * xi) / 2
        p = 1 - D * b
        u = 4 * r * r * b * (1 - b) / d - 1
        return (b, p, *P(t, u))

    xi = J()
    for _ in range(4):
        b, p, f, g, h = pieces(xi)
        xi = d * f / (2 * p * g - t * Y * d * f)
    b, p, f, g, h = pieces(xi)
    assert not (xi * p * g - b * d * f)
    ur = 4 * r * b * (1 - b) * (2 - D) / (d * d)
    bb = t * Y / 2
    ub = 4 * r * r * (1 - 2 * b) * bb / d
    uu = xi * p * h - b * d * g
    H_r = -xi * z * t * b * g + b * z * t * f + uu * ur
    H_b = (p - xi * D * bb) * g - bb * d * f + uu * ub
    br = -H_r / H_b
    U = (z - 4 * r * b * b / xi) / d
    V = (4 * (b * b / xi - r * b * (1 - b) * br / (xi * xi)) - z * t * U) / d
    # Standalone identity check for [T] center displacement.
    score = -z * r * (ell(D) - b * (ell(D * b) - 1)) + (f - 1) * ell(1 - f)
    return U, V, score


def rows():
    assert len(ROWS) == 6
    return J(
        {
            (i, j): Q(v, h)
            for i, (e, h, p) in enumerate(ROWS)
            for j, v in enumerate(p, e)
        }
    )


def main():
    box = zbox()
    zl = Q(7899784213435679581566396181450918710936, 10**40)
    assert box.inside(zl, zl + Q(1, 10**40))
    c = rows()
    assert not (c[0] - z / 2 - Q(7, 12))
    floors = [9783225440, 196582856, 380436793, -9718322, 194837689, -54760576]
    for i, b in enumerate(floors):
        assert c[i].bounds(10) == (b, b + 1)
        print("a", i, c[i].form(), "bounds x10^10", c[i].bounds(10))
    lo, hi = Q(9, 16), Q(19, 32)
    der = sum(
        2 * abs(j * v) * max(lo ** (j - 1), hi ** (j - 1))
        for (i, j), v in c.t.items()
        if i and j
    )
    assert der < 3
    print(
        "Derivative majorant for rows 1 through 5 x10^9, upper", -((-der * 10**9) // 1)
    )
    r = 1 / (1 + s * c)
    u, v, f = branch(s, r)
    u1, v1, f1 = branch(s / (1 + s), (1 + s) * r)
    gap = 1 - ell(-s) + f1 - f
    assert not gap, gap.t
    print("All six displacement rows solve the gap equation through order 7.")
    G = (1 + s) * u1 - u
    H = (1 + s) * (1 + s) * v1 - v
    assert not G[0] and not H[0]
    assert not (G[1] - Q(1, 4)) and not (G[2] - z / 6)
    assert not (H[1] - z / 2) and not (H[2] - (40 * z * z + 10 * z - 1) / 48)
    for j in range(6):
        print("z*g", j, G[j + 1].form(), "bounds x10^16", G[j + 1].bounds())
    for j in range(4):
        print(
            "z^2*[s^%d]s*curvature" % j,
            H[j + 1].form(),
            "bounds x10^16",
            H[j + 1].bounds(),
        )
    print("z*g3", G[4].bounds(30), "x10^-30")
    za = z * z + 5 * z / 12 - Q(1, 24)
    zb = 2 * (H[3] - 2 * z * G[3] - z * za / 3)
    print("z*beta", zb.form(), zb.bounds(24))
    assert zb.form() == (-4, 4608, BETA)
    assert G[3].form() == (-3, 4608, (-9, 9, 72, -95, -133, 60))
    assert G[4].form() == (-4, 829440, (-810, 540, 2565, 270, 17678, 16888, -8645, 810))
    assert H[3].form() == (-4, 9216, (-27, 0, 126, 90, 47, 1018, 1822, 828))
    m = 34267150258064399743133357186
    assert G[4].bounds(30) == (m, m + 1)

    assert G[3].bounds()[1] < 0 < G[4].bounds()[0] and G[5].bounds()[1] < 0
    print(
        "PASS: exact gap, slopes and curvature, no numerical polynomial interpolation."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("No -O")
    with localcontext() as ctx:
        ctx.prec = 155
        main()
