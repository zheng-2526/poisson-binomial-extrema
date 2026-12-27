"""Exact real quadratics, dyadic logarithm bounds, integer polynomials.

Python standard library. No computer algebra system is required.
A quadratic uses a *single* square root. Comparisons may cross fields.
Log enclosures are integer pairs measured in units of 2**(-bits).
"""
from dataclasses import dataclass
from fractions import Fraction as F
from functools import lru_cache
from math import gcd, isqrt


def sign(x):
    return (x > 0) - (x < 0)


def surd_sign(a, b, d):
    if not b or not d:
        return sign(a)
    if not a or sign(a) == sign(b):
        return sign(b)
    return sign(a) * sign(a*a - b*b*d)


@dataclass(frozen=True, slots=True)
class Quad:
    """a + b sqrt(d), with nonsquare d>0 or b=d=0. Use sqrtq for radicals."""
    a: F
    b: F = F(0)
    d: F = F(0)

    def __post_init__(self):
        if not isinstance(self.a, F):
            object.__setattr__(self, 'a', F(self.a))
        if not self.b and self.d:
            object.__setattr__(self, 'd', F(0))

    def __str__(self):
        if self.b:
            return f'({self.a} + ({self.b})*sqrt({self.d}))'
        return str(self.a)

    def _common(self, other):
        if self.d and other.d and self.d != other.d:
            raise ValueError('arithmetic across different quadratic fields')
        return self.d or other.d

    def __add__(self, other):
        if isinstance(other, Quad):
            return Quad(self.a+other.a, self.b+other.b, self._common(other))
        return Quad(self.a+other, self.b, self.d)

    __radd__ = __add__

    def __neg__(self):
        return Quad(-self.a, -self.b, self.d)

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        if not isinstance(other, Quad):
            return Quad(self.a*other, self.b*other, self.d)
        d = self._common(other)
        return Quad(self.a*other.a + self.b*other.b*d,
                    self.a*other.b + self.b*other.a, d)

    __rmul__ = __mul__

    def norm(self):
        return self.a*self.a - self.b*self.b*self.d

    def inverse(self):
        n = self.norm()
        return Quad(self.a/n, -self.b/n, self.d)

    def __truediv__(self, other):
        if isinstance(other, Quad):
            return self * other.inverse()
        return Quad(self.a/other, self.b/other, self.d)

    def __rtruediv__(self, other):
        return self.inverse() * other

    def __pow__(self, n):
        if not isinstance(n, int) or n < 0:
            raise ValueError('expected nonnegative integer exponent')
        if not self.b:
            return Quad(self.a**n)
        out, x = Quad(1), self
        while n:
            if n & 1:
                out *= x
            n >>= 1
            if n:
                x *= x
        return out

    def sgn(self):
        return surd_sign(self.a, self.b, self.d)

    def cmp(self, other):
        if not isinstance(other, Quad) or not other.d or self.d == other.d:
            return (self-other).sgn()
        left = self-other.a
        s, t = left.sgn(), sign(other.b)
        if s != t:
            return sign(s-t)
        return s * (left*left-other.b*other.b*other.d).sgn()

    def bounds(self, bits):
        """Return integer lo,hi with lo <= (2**bits)*self <= hi."""
        scale = 1 << bits
        if not self.b:
            v = self.a.numerator << bits
            d = self.a.denominator
            return v//d, -((-v)//d)
        extra = max(0, self.b.numerator.bit_length()-self.b.denominator.bit_length()+1)
        lower = isqrt((self.d.numerator << (2*(bits+extra))) // self.d.denominator)
        a, b = self.a*scale, self.b/(1 << extra)
        x, y = a+b*lower, a+b*(lower+1)
        if x > y:
            x, y = y, x
        return x.numerator//x.denominator, -((-y.numerator)//y.denominator)


def sqrtq(d):
    d = F(d)
    u, v = isqrt(d.numerator), isqrt(d.denominator)
    if u*u == d.numerator and v*v == d.denominator:
        return Quad(F(u, v))
    return Quad(F(0), F(1), d)


def _small_log(n, d, bits):
    """1 <= n/d <= 2. Directed rounding of the 2 atanh series."""
    if not d <= n <= d*2:
        raise ArithmeticError('log normalization')
    if n == d:
        return 0, 0
    # q=(n-d)/(n+d); compute terms q**(2k+1) with outward rounding.
    lower = ((n-d) << bits)//(n+d)
    upper = lower+1
    q2lo = (lower*lower) >> bits
    q2hi = -((-upper*upper) >> bits)
    lo = hi = 0
    for k in range((bits+2)//3):
        lo += lower//(2*k+1)
        hi += -((-upper)//(2*k+1))
        lower = (lower*q2lo) >> bits
        upper = -((-upper*q2hi) >> bits)
        if upper <= 2:
            # The unadded tail of 2 atanh(q) is at most (9/4) q**(2k+3).
            return 2*lo, 2*hi + 5
    # 2*sum_{r>=m} q**(2r+1)/(2r+1) <= 9**(-m) <= 2**(-bits).
    return 2*lo, 2*hi+1


@lru_cache(maxsize=32)
def log2(bits):
    return _small_log(2, 1, bits)


def _log_dyadic(n, precision, bits):
    # n / 2**precision = (n / 2**b) 2**k
    b = n.bit_length()-1
    k = b-precision
    x, y = log2(bits)
    lo, hi = _small_log(n, 1 << b, bits)
    return lo+min(k*x, k*y), hi+max(k*x, k*y)


@lru_cache(maxsize=512)
def log_bounds(x, bits):
    if x.sgn() <= 0:
        raise ValueError('log argument must be positive')
    # Relative approximation of x, including cancellation in a+b sqrt(d).
    prec = bits
    while True:
        lo, hi = x.bounds(prec)
        if lo > 0 and lo.bit_length() >= bits:
            break
        prec += max(8, bits - max(0,lo).bit_length())
    return _log_dyadic(lo, prec, bits)[0], _log_dyadic(hi, prec, bits)[1]


def _positive_exp(n, bits):
    """Certified exp(n / 2**bits) with n>=0, in units of 2**(-bits)."""
    q = 1 << bits
    s = max(0, n.bit_length()-bits)
    # Reduce the argument to [0,1], then Taylor and squaring.
    u = n >> s
    w = -((-n) >> s)
    lo = hi = termlo = termhi = q
    for i in range(1,bits+2):
        termlo = termlo*u//(q*i)
        termhi = -((-termhi*w)//(q*i))
        lo += termlo
        hi += termhi
        if termhi <= 1:
            break
    hi += termhi  # omitted terms <= last term for i>=1
    for _ in range(s):
        lo = (lo*lo) >> bits
        hi = -((-hi*hi) >> bits)
    return lo, hi


def exp_bounds(n, bits):
    if n >= 0:
        return _positive_exp(n, bits)
    a, b = _positive_exp(-n, bits)
    q2 = 1 << (2*bits)
    return q2//b, -((-q2)//a)
