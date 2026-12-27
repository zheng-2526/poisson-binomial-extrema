"""Exact interval cover for the real-size interpolation."""
from fractions import Fraction as Q
from functools import lru_cache
from math import factorial


B = 10**13


class Interval:
    """The closed interval [lo/B, hi/B]. Integer constants act without scaling loss."""
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi):
        if lo > hi:
            raise ArithmeticError("reversed endpoints")
        self.lo, self.hi = lo, hi

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __add__(self, other):
        if type(other) is int:
            return Interval(self.lo + other*B, self.hi + other*B)
        return Interval(self.lo + other.lo, self.hi + other.hi)

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return (-self) + other

    def __mul__(self, other):
        if type(other) is int:
            a, b = self.lo*other, self.hi*other
            return Interval(a, b) if other >= 0 else Interval(b, a)
        a, b, c, d = self.lo, self.hi, other.lo, other.hi
        products = a*c, a*d, b*c, b*d
        return Interval(min(products)//B, -((-max(products))//B))

    __rmul__ = __mul__

    def __truediv__(self, other):
        if type(other) is int:
            if other <= 0:
                raise ArithmeticError("nonpositive divisor")
            return Interval(self.lo//other, -((-self.hi)//other))
        if other.lo <= 0:
            raise ArithmeticError("divisor not strictly positive")
        a = other.hi if self.lo >= 0 else other.lo
        b = other.lo if self.hi >= 0 else other.hi
        return Interval(self.lo*B//a, -((-self.hi*B)//b))


def box(a, b):
    """Exact endpoints a/1000, b/1000."""
    return Interval(a*(B//1000), b*(B//1000))


one, zero = box(1000, 1000), box(0, 0)
error = Interval(-(B//10**8), B//10**8)


@lru_cache(2048)
def factors(lo, hi):
    t = Interval(lo, hi)
    return [((1-i*t)/((i+1)**2), i, (i+1)**2) for i in range(14, -1, -1)]


def series(t, y):
    """Horner recursion through i=15. Return P, Py, Pyy, Pt, Pyt, Ptt."""
    if not (0 <= y.lo <= y.hi <= 2*B):
        raise ArithmeticError("series domain")
    f, g, u, v, w, h = one, zero, zero, zero, zero, zero
    for a, i, k in factors(t.lo, t.hi):
        common = f+y*g
        h = y*(a*h - 2*i*v/k)
        w = a*(v+y*w) - i*common/k
        u = a*(2*g+y*u)
        v = y*(a*v-i*f/k)
        g = a*common
        f = 1+a*y*f
    return tuple(value + error for value in (f, g, u, v, w, h))


def log_term(x, D, b):
    power_D, power_b, total = D, b*b, one
    for k in range(2, 17):
        total = total + power_D*(1-power_b)/k
        power_D = power_D*D
        power_b = power_b*b
    return -x*(total + Interval(0, (power_D/(17*(1-D))).hi))


def test(mode, t, x, b):
    """Return 1 for a proved sign, 2 outside, 3 away from S=0, 0 to subdivide."""
    D = x*t
    if D.lo > 2*B//5:
        return 2
    D = Interval(D.lo, min(2*B//5, D.hi))
    d, p, J = 1-D, 1-b*D, 2*b-1
    y = x*x*(1-J*J)/(4*d)
    f, g, u, v, w, h = series(t, y)
    if f.lo <= 0:
        return 0
    r = g/f
    S = J*p*r-b*t*d
    if mode == "right":
        return int(S.lo > 0)
    ry = u/f-r*r
    Sb = (2*p-J*D)*r - J*J*p*x*x*ry/d - t*d
    if mode == "slope":
        return int(Sb.lo > 0)
    if S.lo > 0 or S.hi < 0:
        return 3
    E = log_term(x, D, b)
    M = 2*y*r - t*v/f
    U0 = one/2 + E + M
    if mode == "small":
        return int((U0-t/12).lo > 0)
    if mode == "large":
        return int(U0.hi < 0)
    if mode == "early":
        return int((U0-t/(12*(1+t/2)*(1+t/2))).hi < 0)
    if Sb.lo <= 0:
        return 0
    rt = w/f - r*v/f
    LS = J*p*(r+2*y*ry-t*rt)
    H = x*x*LS/(p*d*Sb)
    if mode == "X":
        XS = J*(p*(1+one/d)*y*ry+D*r*(1-b)/d)
        XE = x*(b*b*D/p-one/d)
        XM = (1+one/d)*y*(2*r+2*y*ry-t*rt)
        return int((XE+XM+H*XS).hi < 0)
    if mode == "L":
        LM = (4*y*(g+y*u)-4*t*y*w+t*t*h+t*v)/f - M*M
        return int((E+LM+H*LS+t/6).hi < 0)
    raise ValueError(mode)


def cover(mode, initial):
    stack = [(initial, 0)]
    counts = [0, 0, 0, 0]
    deepest = 0
    while stack:
        region, depth = stack.pop()
        result = test(mode, *region)
        if result:
            counts[result] += 1
            deepest = max(deepest, depth)
            continue
        if depth >= 27:
            raise ArithmeticError(("unproved box", mode, depth))
        widths = [(a.hi-a.lo)*w for a, w in zip(region, (2, 1, 1))]
        k = widths.index(max(widths))
        a = region[k]
        m = (a.lo + a.hi)//2
        if not a.lo < m < a.hi:
            raise ArithmeticError("cannot bisect")
        for half in (Interval(a.lo, m), Interval(m, a.hi)):
            child = region[:k] + (half,) + region[k+1:]
            stack.append((child, depth+1))
    return counts[1], counts[2], counts[3], deepest


def check_interpolation():
    if not (4*Q(16**3, factorial(16))/(1-Q(1, 10)) < Q(1, 10**8)
            and B % 10**8 == 0):
        raise ArithmeticError("series remainder or grid")
    t, x, b = box(0, 500), box(0, 2100), box(500, 700)
    regions = [
        ("slope", (t, x, b)),
        ("right", (t, x, box(700, 700))),
        ("small", (t, box(0, 550), b)),
        ("large", (t, box(825, 2100), b)),
        ("early", (box(330, 500), box(750, 825), b)),
        ("L", (t, box(550, 825), b)),
        ("X", (t, box(350, 1125), b)),
    ]
    total = 0
    print("Region    proved  outside  no root  depth")
    for mode, region in regions:
        n, m, k, depth = cover(mode, region)
        print(f"{mode:8s}{n:8d}{m:9d}{k:9d}{depth:7d}")
        total += n+m+k
    print(f"Interpolation: {len(regions)} regions, {total} leaves.")


if __name__ == "__main__":
    check_interpolation()
