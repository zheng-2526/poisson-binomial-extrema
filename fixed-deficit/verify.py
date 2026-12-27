"""Finite bounds and transition intervals. Run with Python 3.9 or later."""
from fractions import Fraction as Q
from functools import lru_cache
from math import comb, factorial

from interpolation import check_interpolation


def require(ok, label):
    if not ok:
        raise ArithmeticError(label)


def exp_bounds(x, degree=28):
    """Positive partial sum and the first omitted term times a geometric bound."""
    x = Q(x)
    require(0 <= x < degree + 2, "exponential argument")
    lower = sum(x**k / factorial(k) for k in range(degree + 1))
    tail = x**(degree + 1) / factorial(degree + 1) / (1 - x/(degree + 2))
    return lower, lower + tail


def bessel(v, j):
    """I_0 or I_1, indexed starting at k=0 in both cases."""
    require(j in (0, 1) and 0 < v < 36, "Bessel argument")

    def term(k):
        return (v/2)**(2*k+j) / (factorial(k)*factorial(k+j))

    lower = sum(term(k) for k in range(17))
    return lower, lower + term(17) / (1 - (v/36)**2)


def scalars():
    def atan(m):
        x = Q(1, m)
        a = sum((-1)**i * x**(2*i+1)/(2*i+1) for i in range(8))
        return a, a + x**17/17

    # Machin's formula, with alternating series bounds.
    pi_lo, pi_hi = Q(314, 100), Q(22, 7)
    require(pi_lo < 16*atan(5)[0] - 4*atan(239)[1], "pi lower")
    require(pi_hi > 16*atan(5)[1] - 4*atan(239)[0], "pi upper")
    require(2*pi_hi*exp_bounds(Q(2, 3))[1] < 16, "Cauchy estimate")
    low, high = Q(111, 100), Q(1133, 1000)
    require(exp_bounds(Q(1, 10))[1] < low, "logarithmic benchmark")
    for d, goal in [(Q(1, 4), low), (Q(7, 20), high), (Q(16, 25), high)]:
        require((1-d)*exp_bounds(2*d)[0] > goal**2, ("single trial", d))

    # The two-term lower bound G(x,p).
    left, right, p = Q(4, 15), Q(2, 5), Q(4, 5)
    require(Q(1, 4) - 5/(64*left) + right*(Q(1, 2)-right)
            + left**4/(1+left**2) > 0, "G increasing in p")
    require(-1/(2*right**2) + 1/(32*right**3) + Q(5, 2) < 0, "log G concave")
    for x in (left, right):
        arg = 2*(2*x + x*(1-p)/(2*p) - 5*(1-p)/(64*x))
        require(2*pi_lo*x*(1+p)*(1+x*x/p)**2 > high**2*exp_bounds(arg)[1],
                ("balanced witness", x))

    def f2_upper(v):
        return 2*pi_hi*v*bessel(v, 0)[1]**2 / exp_bounds(2*v)[0]

    v0, r, cap = Q(5, 3), Q(14142, 10000), Q(1116, 1000)
    require(bessel(v0, 1)[1] < (1-1/(2*v0))*bessel(v0, 0)[0], "F decreasing")
    require(r*r < 2 and 2*pi_hi*v0*r*r < cap**2*exp_bounds(2*r)[0], "Poisson mode")
    require(f2_upper(v0) < cap**2, "Fourier cutoff")
    require(cap**2*exp_bounds(Q(2, 72))[1] < high**2, "large deficit")
    factor = exp_bounds(2*(Q(1, 72) + Q(2, 45)))[1]
    require(f2_upper(Q(7, 2))*factor < low**2, "smaller deficit")
    require(f2_upper(Q(3))*factor < high**2, "positive displacement")

    # A feasible two-trial law improves on the single trial at d=5/8.
    d, p = Q(5, 8), Q(3, 4)
    c = d/p
    mass = (1-p)**2*(1-c)**2 + 2*c*(1-p)*(1-c) + c*c/2
    require(exp_bounds(2*p-d)[0]*mass > 1, "first crossing")
    print("Scalar bounds, including the witness at 5/8, passed.")


class Poly:
    """Bivariate integer polynomials, keyed by ordinary monomial exponents."""
    def __init__(self, data):
        if isinstance(data, Poly):
            self.coef = data.coef
        elif isinstance(data, dict):
            self.coef = {k: v for k, v in data.items() if v}
        else:
            require(type(data) is int, "integer coefficient")
            self.coef = {(0, 0): data} if data else {}

    def __add__(self, other):
        out = self.coef.copy()
        for k, v in Poly(other).coef.items():
            out[k] = out.get(k, 0) + v
        return Poly(out)

    __radd__ = __add__

    def __neg__(self):
        return (-1)*self

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        out = {}
        for (i, j), a in self.coef.items():
            for (k, l), b in Poly(other).coef.items():
                key = (i+k, j+l)
                out[key] = out.get(key, 0) + a*b
        return Poly(out)

    __rmul__ = __mul__

    def __pow__(self, n):
        require(type(n) is int and n >= 0, "nonnegative power")
        out = Poly(1)
        for _ in range(n):
            out = out*self
        return out

    def at(self, x, y):
        return sum(v*x**i*y**j for (i, j), v in self.coef.items())


X, Y = Poly({(1, 0): 1}), Poly({(0, 1): 1})


@lru_cache(None)
def transform(n, edge):
    """Row k holds coefficients in u of D^(n-k)(l+r*u)^k(1+u)^(n-k)."""
    l, r, D = edge
    require(l <= r and D > 0, "edge")
    return [[D**(n-k) * sum(comb(k, s)*l**(k-s)*r**s*comb(n-k, i-s)
                            for s in range(max(0, i+k-n), min(i, k)+1))
             for i in range(n+1)] for k in range(n+1)]


def positive(poly, x, y):
    """Test every coefficient after clearing both denominators."""
    n = max(i for i, j in poly.coef)
    m = max(j for i, j in poly.coef)
    A, B = transform(n, x), transform(m, y)
    middle = [[0]*(m+1) for _ in range(n+1)]
    for (k, l), c in poly.coef.items():
        for i in range(n+1):
            middle[i][l] += c*A[k][i]
    for row in middle:
        for j in range(m+1):
            if sum(row[l]*B[l][j] for l in range(m+1)) <= 0:
                return False
    return True


def halves(edge):
    l, r, D = edge
    return (2*l, l+r, 2*D), (l+r, 2*r, 2*D)


def cover(poly, x, y, diagonal=False, depth=0):
    """Return positive leaves, discarded leaves and maximum depth."""
    if diagonal and 5*x[0]*y[0] > 3*x[2]*y[2]:  # pc > 3/5 throughout
        return 0, 1, depth
    if positive(poly, x, y):
        return 1, 0, depth
    require(depth < 16, ("unproved rectangle", x, y))
    if depth % 2:
        boxes = [(x, b) for b in halves(y)]
    else:
        boxes = [(a, y) for a in halves(x)]
    left, right = [cover(poly, a, b, diagonal, depth+1) for a, b in boxes]
    return left[0]+right[0], left[1]+right[1], max(left[2], right[2])


def report(name, results):
    print(f"{name}: {len(results)} polynomials, "
          f"{sum(r[0] for r in results)} positive leaves, "
          f"{sum(r[1] for r in results)} outside, depth {max(r[2] for r in results)}.")


def charlier():
    t, z = X, Y
    L = 1-t*z
    S = [Poly(1), z]
    for k in range(1, 10):
        S.append(t**(k % 2)*(z-k)*S[-1] - k*L*S[-2])
    box = (0, 1, 2), (-1, 1, 1)
    results = []
    for sign in (-1, 1):
        D = 80*L**2 + 48*S[2]*L - 3*sign*S[4]
        results.append(cover(D, *box))
        results.append(cover(D**2 - 256*t*L*S[3]**2, *box))
    a = (8, 22, 56, 140, 450, 1500)
    b = (12, 25, 65, 220, 1050, 4600)
    for k, (A, B) in enumerate(zip(a, b), 5):
        T = t**(k % 2)*S[k]**2
        require(T.at(1, 0) < A*A, ("h=1", k))
        results.append(cover(A*A*L**k - T, box[0], (0, 0, 1)))
        results.append(cover(B*B*L**k - T, *box))
        require(Q(A*B, factorial(k)) <= (Q(4, 5) if k <= 8 else 2), ("product", k))
    tail = 4*Q(10, 3)/2**9/(1-Q(21, 40))
    bound = Q(4, 5)*sum(Q(1, 2**(k-2)) for k in range(5, 9))
    bound += 2*(Q(1, 128)+Q(1, 256)) + tail
    require(bound == Q(1939, 7296) < Q(9, 32), "Charlier tail")
    report("Charlier", results)


def small_sizes():
    p, c = X, Y
    edge = (1, 4, 4)
    off, diag = [], []
    for h in range(1, 6):
        taylor = sum((factorial(23)//factorial(k))*(p*(c-h))**k for k in range(24))
        for j in range(2, 6):
            mass = sum(comb(h, i)*(factorial(j)//factorial(j-i))*c**i*h**(h-i)
                       * (1-p)**(h-i)*(1-c)**(j-i) for i in range(min(h, j)+1))
            poly = h**h*taylor - factorial(23)*mass
            (diag if h == j else off).append(cover(poly, edge, edge, h == j))
    report("Small off-diagonal", off)
    report("Small diagonal", diag)


def branch(h, d):
    """Enclose A and B in the branch value exp(A)*B at a rational deficit."""
    if h == 1:
        return d, d, Q(1), Q(1)

    def lag(y):
        return sum(comb(h, i)*y**i/factorial(i) for i in range(h+1))

    lo, hi = d, Q(1)
    for _ in range(128):
        p = (lo+hi)/2
        y = h*(1-p)*(p-d)/d
        derivative = sum(comb(h, i)*y**(i-1)/factorial(i-1) for i in range(1, h+1))
        sign = (p-1)*lag(y) + p*(1+d-2*p)*derivative/d
        if sign > 0:
            lo = p
        else:
            hi = p
    lower = factorial(h)*(d/(h*hi))**h*lag(h*(1-hi)*(lo-d)/d)
    upper = factorial(h)*(d/(h*lo))**h*lag(h*(1-lo)*(hi-d)/d)
    return h*lo, h*hi, lower, upper


def compare(h, d):
    a, b, u, v = branch(h, d)
    c, e, w, z = branch(h+1, d)
    require(c > b and min(u, w) > 0, "positive exponent gap and factors")
    if exp_bounds(c-b, 48)[0]*w > v:
        return 1
    if exp_bounds(e-a, 48)[1]*z < u:
        return -1
    raise ArithmeticError(("unresolved endpoint", h, d))


def transitions():
    lower = (618076558848248186647753, 736566450506701855541565,
             801975720215016848455664, 841550305710096599662586,
             867980441225874914463193, 886865783730354207025364)
    for h, m in enumerate(lower, 1):
        left, right = Q(m, 10**24), Q(m+1, 10**24)
        if h == 1:
            a, b = Q(3, 5), Q(5, 8)
        else:
            a = Q(5, 8) if h == 2 else 1-Q(33, 40*h)
            b = 1-Q(11, 20*(h+1))
        require(a < left < right < b, ("theorem interval", h))
        require(compare(h, left) < 0 < compare(h, right), ("transition", h))
        print(f"0.{m:024d} < d_{h} < 0.{m+1:024d}")


if __name__ == "__main__":
    scalars()
    charlier()
    small_sizes()
    check_interpolation()
    transitions()
    print("All exact checks passed.")
