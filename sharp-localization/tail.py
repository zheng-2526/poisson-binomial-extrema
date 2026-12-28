"""Independent uniform proof by alpha=n(2b-1), direct x shift and
absolute error budgets for Taylor polynomials. The variable X receives the shift directly."""

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from enclosure import Box, Q, point, hull, SCALE
from finite import zbox, uv, Vx
from decimal import localcontext
from math import factorial

K = 16
M = 10
N = 28
h = hull(0, Q(1, K))
zero = point(0)
one = point(1)


def ceil(a, b):
    return -((-a) // b)


def radius(r):
    assert r >= 0
    return Box(-r, r)


class TM:
    """sum_{j<m} c[j]*s^j + rho(s)*s^m, |rho| <= e/SCALE."""

    def __init__(self, c, e=0):
        assert type(e) is int and e >= 0 and c
        assert all(type(a) is Box for a in c)
        self.c = tuple(c)
        self.e = e

    def coerce(self, x):
        if type(x) is TM:
            assert len(self.c) == len(x.c)
            return x
        return TM([point(x)] + [zero] * (len(self.c) - 1))

    def __getitem__(self, j):
        return self.c[j]

    def __neg__(self):
        return TM([-x for x in self.c], self.e)

    def __add__(self, v):
        v = self.coerce(v)
        return TM([a + b for a, b in zip(self.c, v.c)], self.e + v.e)

    __radd__ = __add__

    def __sub__(self, v):
        return self + (-v)

    def __rsub__(self, v):
        return -self + v

    def norm(self):
        a = self.e
        for b in reversed(self.c):
            a = ceil(a, K) + b.absmax()
        return a

    def eval(self, j=0):
        w = radius(self.e)
        for a in reversed(self.c[j:]):
            w = a + h * w
        return w

    def remove(self):
        assert self[0].lo <= 0 <= self[0].hi
        return TM(self.c[1:], self.e)

    def __mul__(self, v):
        if type(v) is not TM:
            a = point(v)
            return TM([x * a for x in self.c], ceil(self.e * a.absmax(), SCALE))
        m = len(self.c)
        assert m == len(v.c)
        f = [zero] * (2 * m - 1)
        for i, a in enumerate(self.c):
            if a.absmax():
                for j, b in enumerate(v.c):
                    if b.absmax():
                        f[i + j] += a * b
        # The absolute tail includes both crossed errors (the overlap is
        # intentionally charged twice), as well as truncated polynomial terms.
        discarded = 0
        for a in reversed(f[m:]):
            discarded = ceil(discarded, K) + a.absmax()
        return TM(f[:m], discarded + ceil(self.e * v.norm() + v.e * self.norm(), SCALE))

    __rmul__ = __mul__

    def __truediv__(self, v):
        if type(v) is not TM:
            a = point(v)
            assert a.lo > 0
            return TM([x / a for x in self.c], ceil(self.e * SCALE, a.lo))
        assert len(v.c) == len(self.c)
        r = list(self.c)
        b = v[0]
        q = []
        for i in range(len(r)):
            z = r[i] / b
            q.append(z)
            for j in range(i + 1, len(r)):
                r[j] -= z * v[j - i]
        a = TM(q)
        inf = v.eval().lo
        assert inf > 0, ("division", v.eval())
        # By formal long division, terms below m in numerator-v*a vanish.
        return TM(q, ceil((self.e + (v * a).e) * SCALE, inf))

    def __rtruediv__(self, v):
        return self.coerce(v) / self


s = TM([zero, one] + [zero] * (M - 2))
unit = s.coerce(1)


def pack(c):
    assert len(c) <= M
    return TM(c + [zero] * (M - len(c)))


def widen(r):
    return TM(
        [radius(ceil(r.numerator * SCALE * K**j, r.denominator)) for j in range(M)],
        ceil(r.numerator * SCALE * K**M, r.denominator),
    )


tail = widen(Q(2 * (N + 1) ** 2, 4 ** (N + 1) * factorial(N + 1)))


def ratios(t, y):
    # P, y P_y, y^2 P_yy are sums of term_j times 1, j, j(j-1).
    assert t.norm() <= SCALE and 4 * y.norm() <= SCALE
    term = P = unit
    A = B = unit * 0
    for j in range(1, N + 1):
        term = term * y * (1 - (j - 1) * t) / (j * j)
        P += term
        A += term * j
        B += term * (j * (j - 1))
    P += tail
    A += tail
    B += tail
    R = A / (P * y)
    Ry = B / (P * y * y) - R * R
    return R, Ry


def branch(t, x):
    d = 1 - t * x

    def full(a):
        b = (1 + t * a) / 2
        p = 1 - b * t * x
        y = x * x * b * (1 - b) / d
        r, ry = ratios(t, y)
        return b, p, r, ry, d / (2 * p * r - t * d)

    a = s * 0
    # The map d/(2pR-td) depends on alpha only through p and b(1-b),
    # whose alpha dependence starts at t^2. Five iterations give 10 terms.
    for _ in range((M + 1) // 2):
        a = TM(full(a)[-1].c)
    for e in (1, 4, 16, 64, 256, 1024):
        alpha = TM(a.c, e * SCALE)
        b, p, r, ry, out = full(alpha)
        if out.e < alpha.e:
            break
    assert out.e < alpha.e, (e, ceil(out.e, SCALE))
    assert (
        alpha.eval().inside(0, 1)
        and b.eval().inside(".49", ".6")
        and (b - Q(1, 2)).eval(1).lo > 0
    )
    assert d.eval().lo > 0 and p.eval().lo > 0
    Ha = (
        (p - alpha * x * t * t / 2) * r
        - alpha * alpha * p * ry * x * x * t * t / (2 * d)
        - t * d / 2
    )
    Hx = (
        -alpha * b * t * r
        + alpha * p * ry * x * b * (1 - b) * (1 + d) / (d * d)
        + t * b
    )
    U, V = uv(alpha, t, x, d, b, Ha, Hx)
    print(
        "alpha map e, image radius x10^6",
        e,
        ceil(out.e * 10**6, SCALE),
        "Ha lower x10^6",
        Ha.eval().lo * 10**6 // SCALE,
    )
    return U, V, Vx(t, x, d, alpha, b, p, r, ry, Ha, Hx, V)


def compute(z, delta):
    # [T] Theorem 1. Only rounded coefficient intervals are used.
    floors = [9783225440, 196582856, 380436793, -9718322, 194837689, -54760576]
    c = pack(
        [hull(Q(a, 10**10), Q(a + 1, 10**10)) for a in floors] + [hull(".011", ".014")]
    )
    assert c.eval().inside(".97", 1)
    X = z / (unit + s * c) + pack([zero] * 4 + [delta])
    assert X.eval().inside(".74", ".8")
    a, b, bx = branch(s, X)
    e, f, fx = branch(s / (1 + s), (1 + s) * X)
    # Constant zero follows from identical t,x at s=0.
    G = ((1 + s) * e - a).remove()
    W = ((1 + s) * (1 + s) * f - b).remove()
    Wx = ((1 + s) * (1 + s) * (1 + s) * fx - bx).remove()
    return G, W, Wx


def main(k):
    global K, h, tail
    K = k
    h = hull(0, Q(1, K))
    tail = widen(Q(2 * (N + 1) ** 2, 4 ** (N + 1) * factorial(N + 1)))
    print("k >=", K, "order", M, "terms through", N, "outputs x10^12 unless marked")
    z = zbox()
    L = 1 / (4 * z)
    gamma = (40 * z * z + 10 * z - 1) / (48 * z * z)
    ac = z + Q(5, 12) - 1 / (24 * z)
    center, Y, _ = compute(z, zero)
    g, W, Wx = compute(z, hull("-.001", ".001"))
    assert (center[0] - L).lo <= 0 <= (center[0] - L).hi
    print("central u, s^0,...,s^3, E", *center.c[:4], center.eval(4))
    print("direct shifted u, s^0,...,s^3, E", *g.c[:4], g.eval(4))
    print("strip h, s^0,...,s^2, naive T", *W.c[:3], W.eval(3))
    T = Y.eval(3) + Wx.eval() * h * hull("-.001", ".001")
    print("center T, strip Wx, certified strip T", Y.eval(3), Wx.eval(), T)
    print("strip h, J", W.eval(), W.eval(2))
    assert W.eval().inside(".632", ".701")
    assert Wx.eval().inside("-.77351", "-.71821")
    A = 1 / z - 1 / (2 * z * z) + 1 / (8 * z * z * z)
    print("third derivative limit, linear term, remainder", A, -Wx[1], -Wx.eval(2))
    assert (A + Wx[0]).lo <= 0 <= (A + Wx[0]).hi
    assert (-Wx[1]).inside(".884", ".885") and (-Wx.eval(2)).inside("-1.378", "-1.230")
    m3 = Q(".884") - Q("1.378") * (1 + Q(1, K)) + Q("1.230") / (1 + Q(1, K))
    assert m3 > Q(".57")
    print("normalized lower bound for decreasing scaled third derivative:", m3)
    assert center.eval(4).inside("-.016", "-.012")
    assert center[2].inside("-.013", "-.012") and center[3].inside(".043", ".044")
    assert center[4].inside("-.016", "-.015") and center[5].inside(".029", ".030")
    assert W.eval(2).inside(".28", ".30") and T.inside("-.114", "-.102")
    assert gamma.inside("1.06", "1.07")
    # Each x and y can be shifted separately. MVT and strip curvature
    # permit an independent additive budget of 0.001*s^4 for u.
    u = TM([L, point(Q(1, 6)), center[2], center[3], hull("-.017", "-.011")])
    v = TM([2 * L, gamma, W[2], T, zero])
    result = (v / (2 * u) - 1).remove()
    print("R-k, a,beta,C", *result.c[:2], result.eval(2))
    assert result[1].inside("-.099", "-.098")
    assert result.eval(2).inside("-.226", "-.193")
    assert u.eval().inside(".31", ".6")
    assert ac.inside("1.153", "1.154")
    assert (result[0] - ac).lo <= 0 <= (result[0] - ac).hi
    assert (result.eval(1)).inside("-.6", 0)
    q = Q(1, K)
    margins = [
        Q(1, 6) - Q(".026") * q - Q(".017") * (1 + q) * q * q,
        Q(".012") - Q(".088") * q - Q(".017") * (1 + q) * q,
        Q(".043") - Q(".017") * (1 + q),
        Q("1.06") - Q(".30") * (1 + q),
        Q("1.153") - Q(".198") * q - Q(".226") * (1 + q) * q,
        Q(".098") - Q(".033"),
    ]
    assert min(margins) > 0 and Q("-.012") + Q(".044") * q < 0
    print("adjacent lower bounds x10^8", [m * 10**8 // 1 for m in margins])
    print("PASS")


if __name__ == "__main__":
    with localcontext() as ctx:
        ctx.prec = 155
        main(16)
