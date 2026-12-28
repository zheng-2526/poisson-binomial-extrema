"""Fixed-grid outward enclosures for the independent checks."""

from fractions import Fraction as Q
from decimal import Decimal as D

if not __debug__:
    raise SystemExit("Use Python without -O")
SCALE = 1 << 456


def floor(x):
    return x.numerator // x.denominator


def ceil(x):
    return -floor(-x)


def bounds(x):
    if type(x) is int:
        return x * SCALE, x * SCALE
    if type(x) is Box:
        return x.lo, x.hi
    r = Q(x) * SCALE
    return floor(r), ceil(r)


def hull(lo, hi):
    return Box(bounds(lo)[0], bounds(hi)[1])


def point(x):
    return Box(*bounds(x))


def join(values):
    return Box(min(x.lo for x in values), max(x.hi for x in values))


class Box:
    __slots__ = ("lo", "hi")

    def __init__(self, a, b):
        assert type(a) is int and type(b) is int and a <= b, (a, b)
        self.lo, self.hi = a, b

    def __repr__(self):
        return str(self.digits(12))

    def digits(self, n):
        return self.lo * 10**n // SCALE, -((-self.hi) * 10**n // SCALE)

    def mid(self):
        return D(self.lo + self.hi) / (2 * SCALE)

    def inside(self, a, b):
        return Q(a) * SCALE < self.lo <= self.hi < Q(b) * SCALE

    def __neg__(self):
        return Box(-self.hi, -self.lo)

    def __add__(self, x):
        if type(x) not in (Box, Q, int):
            return NotImplemented
        a, b = bounds(x)
        return Box(self.lo + a, self.hi + b)

    __radd__ = __add__

    def __sub__(self, x):
        return self + (-x)

    def __rsub__(self, x):
        return (-self) + x

    def __mul__(self, x):
        if type(x) not in (Box, Q, int):
            return NotImplemented
        if type(x) is int:
            return (
                Box(self.lo * x, self.hi * x)
                if x >= 0
                else Box(self.hi * x, self.lo * x)
            )
        a, b = bounds(x)
        m, n = self.lo, self.hi
        if m >= 0 and a >= 0:
            lo, hi = m * a, n * b
        elif n <= 0 and b <= 0:
            lo, hi = n * b, m * a
        elif m >= 0 and b <= 0:
            lo, hi = n * a, m * b
        elif n <= 0 and a >= 0:
            lo, hi = m * b, n * a
        else:
            l = [m * a, m * b, n * a, n * b]
            lo, hi = min(l), max(l)
        return Box(lo // SCALE, -((-hi) // SCALE))

    __rmul__ = __mul__

    def __truediv__(self, x):
        if type(x) not in (Box, Q, int):
            return NotImplemented
        a, b = bounds(x)
        assert a > 0, x
        return Box(
            self.lo * SCALE // (a if self.lo < 0 else b),
            -((-self.hi * SCALE) // (b if self.hi < 0 else a)),
        )

    def __rtruediv__(self, x):
        return point(x) / self

    def __pow__(self, k):
        assert type(k) is int and k >= 0
        a = self
        v = point(1)
        while k:
            if k % 2:
                v = v * a
            k //= 2
            if k:
                a = a * a
        return v

    def absmax(self):
        return max(-self.lo, self.hi)

    def left(self):
        return Box(self.lo, self.lo)

    def right(self):
        return Box(self.hi, self.hi)


def self_checks():
    allpoints = [-SCALE - 13, -SCALE, -8, -1, 0, 1, 3, SCALE // 3, SCALE, SCALE + 13]
    intervals = [Box(a, b) for a in allpoints for b in allpoints if a <= b]
    for x in intervals:
        for y in intervals:
            m = x * y
            for a in (x.lo, x.hi):
                for b in (y.lo, y.hi):
                    assert m.lo * SCALE <= a * b <= m.hi * SCALE
                    if y.lo > 0:
                        q = x / y
                        assert q.lo * b <= a * SCALE <= q.hi * b
    print("grid arithmetic boundary tests:", len(intervals) ** 2)


if __name__ == "__main__":
    self_checks()
