"""Exact spot checks and algebra for the first-descent paper, standard library only."""

from fractions import Fraction as F
from itertools import combinations_with_replacement, product
from math import factorial


def check(condition, name):
    if not condition:
        raise ArithmeticError(name)


def show(xs):
    return "[" + ", ".join(map(str, xs)) + "]"


def masses(row):
    """Integer numerators over the common denominator 6**len(row)."""
    a = [1]
    for p in row:
        a = [(6-p)*l + p*r for l, r in zip(a+[0], [0]+a)]
    return a


def finite_checks():
    rows = descents = ties = equalities = 0
    for n in range(1, 7):
        for row in combinations_with_replacement(range(7), n):
            var = F(sum(a*(6-a) for a in row), 36)
            if not var:
                continue
            rows += 1
            interior = [a for a in row if 0 < a < 6]
            N, mean = len(interior), F(sum(row), 6)
            # Two trailing zeros also give f[-1] = 0.
            f = masses(row) + [0, 0]
            support = [j for j, a in enumerate(f) if a]
            modes = [j for j in support if f[j] == max(f)]
            delta = {j: 1-F(f[j-1]*f[j+1], f[j]**2) for j in support}
            check(all(v > 0 for v in delta.values()), ("log concavity", row))
            for j in support[1:]:
                check(abs(1/delta[j]-1/delta[j-1]) < 1, ("propagation", row, j))
            for c in modes:
                d = abs(c-mean)
                equal = len(set(interior)) == 1 and (N+1)*interior[0] % 6 == 0
                check(var >= d*d and delta[c] >= 1/(1+var-d*d), ("mode", row, c))
                check((delta[c] == 1/(1+var-d*d)) == equal, ("equality", row, c))
                equalities += equal
            D = next((j for j in support if f[j] < f[j-1]), None)
            check(D is not None or var < 1, ("existence", row))
            if D is None:
                continue
            descents += 1
            ties += len(modes) == 2
            check(D == modes[-1]+1 and delta[D] > 1/(var+2-F(1, N)), ("descent", row))
            if var >= 1:
                check(var*delta[D] > F(1, 3), ("constant", row))
            if D == support[0]+1:
                continue
            for i, a in enumerate(row):
                if not 0 < a < 6:
                    continue
                g = masses(row[:i]+row[i+1:])
                p = F(a, 6)
                z, b = F(a*g[D-1], f[D]), F(a*g[D-2], f[D-1])
                Y = z-b
                loss = Y-z*(1-z)+p*(1-p)
                check(Y > 0 and loss > Y*Y and (a < 3 or loss >= Y),
                      ("conditional variance", row, i))
    check(min(ties, equalities) > 0, "exercise both kinds of ties")
    print("Grid 0/6 through 6/6, lengths 1 to 6")
    print(f"  {rows} positive-variance rows")
    print(f"  {descents} descents, {ties} after a tie, {equalities} modal equalities")


def modal_algebra():
    # Each variable has degree at most four, and q at most one.
    # The interpolation grids therefore check the polynomial identities.
    for a, b, c, d, e in product(range(5), repeat=5):
        left, mid, right = b*b-a*c, c*c-b*d, d*d-c*e
        minor = c**3-2*b*c*d+a*d*d+b*b*e-a*c*e
        check(mid*mid-left*right == c*minor, "Toeplitz determinant")
        for q in (0, 1):
            p = 1-q
            val = (q*c+p*b)*mid + (q*e+p*d)*left - (q*d+p*c)*(b*c-a*d)
            check(val == q*minor, "single-deletion cubic")
    for T, t, d, v in product(range(4), repeat=4):
        lhs = (T+t)*(T+1+d-v)-(T+1)*(T+d)
        check(lhs == (T+t)*(t-v)+(t-d)*(1-t), "modal factorization")
    print("Polynomial identities for deletion and the modal bound passed")


class Jet:
    """Ordinary Taylor coefficients in Q[t]/(t^3)."""

    def __init__(self, a=0, b=0, c=0):
        self.v = F(a), F(b), F(c)

    @staticmethod
    def lift(x):
        return x if isinstance(x, Jet) else Jet(x)

    def __add__(self, x):
        return Jet(*(a+b for a, b in zip(self.v, self.lift(x).v)))

    def __neg__(self):
        return Jet(*(-a for a in self.v))

    def __sub__(self, x):
        return self + (-self.lift(x))

    def __rsub__(self, x):
        return -self + x

    def __mul__(self, x):
        a, b, c = self.v
        d, e, f = self.lift(x).v
        return Jet(a*d, a*e+b*d, a*f+b*e+c*d)

    def __truediv__(self, x):
        a, b, c = self.lift(x).v
        return self * Jet(1/a, -b/a**2, (b*b-a*c)/a**3)

    __radd__ = __add__
    __rmul__ = __mul__


def branch():
    t = Jet(0, 1)

    def equations(q, y):
        return (q/((1+t*q)*(1+t*q)) + y*(1-y)-1,
                q-1-y*(2*q-1-(1-t)*q*q/2))

    q, y = Jet(1), Jet()
    for k, step in enumerate([t, t*t], 1):
        v, g = equations(q, y)
        dy = F(2, 3)*(g.v[k]-v.v[k])
        q += (-v.v[k]-dy)*step
        y += dy*step
    check(all(not any(j.v) for j in equations(q, y)), "variance and tie")
    check(q.v == (1, F(2, 3), F(41, 27)) and y.v == (0, F(4, 3), -F(2, 27)),
          "candidate parameters")

    # Logarithmic derivative of (1+t*q*z)^(1/t) gives the recurrence.
    v = [Jet(1)]
    a = [y]
    for j in range(1, 5):
        term, total = q, Jet()
        for k in range(1, j+1):
            total += term*v[j-k]
            term *= -t*q
        v.append(total/j)
        a.append((1-y)*v[j-1]+y*v[j])
    check(a[1].v == a[2].v == (1, 0, F(8, 9)), "tied masses")
    check(a[3].v == (F(1, 2), -F(5, 18), F(53, 81)), "third mass")
    check(a[4].v == (F(1, 6), -F(1, 3), F(13, 36)), "fourth mass")
    s = F(2, 3)-a[2]*a[4]/(a[3]*a[3])
    sn = s.v[0]+s.v[1]*(t+t*t)+s.v[2]*t*t
    check(s.v == (0, F(16, 27), F(139, 243)), "gap in t")
    check(sn.v == (0, F(16, 27), F(283, 243)), "gap in 1/n")
    print("Candidate, coefficients in increasing powers of t = 1/(n-1)")
    for name, poly in zip(("Q", "y", "a1=a2", "a3", "a4", "s*"), (q, y, *a[2:], s)):
        print(f"  {name:5s} {show(poly.v)}")
    print("  s* in powers of 1/n", show(sn.v))

    for b, k, expected in [(2, 1, -1), (F(4, 3), 2, -F(1, 9))]:
        q, y = Jet(1), b*t
        for j, step in enumerate([t, t*t], 1):
            q -= equations(q, y)[0].v[j]*step
        v, g = equations(q, y)
        check(not any(v.v) and not any(g.v[:k]) and g.v[k] == expected,
              ("direction example", b))
        print(f"  y = {b} t gives a2-a1 leading term {expected} t^{k}")


def comparison():
    # Perturb actual masses times e, omitting the factorial normalization.
    def atom(j):
        return F(1, factorial(j)) if j >= 0 else F(0)

    dg, ds = [], []
    # Columns encode changes in (h, lambda, A, B, C), in that order.
    for h, lm, a, b, c in [(1, 1, 0, 0, 0), (0, 1, 1, 0, 0),
                           (0, -1, 0, 1, 0), (0, -1, 0, 0, -1)]:
        f = []
        for j in range(4):
            val = atom(j)
            shift = (lm*(atom(j-1)-val) - F(a, 2)*(atom(j-2)-2*atom(j-1)+val)
                     + b*(atom(j+1)-val) - F(c, 2)*(atom(j+2)-2*atom(j+1)+val))
            f.append(Jet(val, shift))
        g = f[1]-f[0]
        s = Jet(1, h)*(1-f[1]*f[3]/(f[2]*f[2]))-F(1, 3)
        dg.append(g.v[1])
        ds.append(s.v[1])
    check(dg == [1, 2, -F(3, 2), -F(2, 3)], "tie derivatives")
    check(ds == [F(1, 3), F(2, 3), -F(1, 18), F(7, 180)], "gap derivatives")
    multiplier = ds[2]/dg[2]
    reduced = [s-multiplier*g for s, g in zip(ds, dg)]
    check(reduced[2] == 0, "eliminate d")
    reduced[2] = multiplier
    check(reduced == [F(8, 27), F(16, 27), F(1, 27), F(103, 1620)], "comparison")
    print("Derivatives on (h, Delta, d, R)")
    print("  G", show(dg))
    print("  s", show(ds))
    print("  s on (h, Delta, G, R)", show(reduced))
    return min(reduced)


def bounds(least):
    # Worst endpoints for the scalar majorants in the appendix.
    eta, rho = F(1, 10**6), F(1, 6000)
    eps, u = eta**2, rho**2
    t = eps/(1-eps)
    lo, hi = F("0.99"), F("1.01")
    check(t < F("0.01") and 1-20*t-2*t*t > 0, "candidate bracket")
    check((1+t)**2/(1-eps) <= F("1.001") and F("1.001")+2/(1-eps) < 5,
          "candidate moments")
    check(4*rho + F(8, 3)*(1+rho**3)/(1-2*rho) <= 4, "single log tail")
    check(1/(1-5*u) < 2 and 4+25*rho < 5 and 4+5*rho < 5, "exponential")
    check(90*u < F("0.01") and 5*u < lo/3 and hi < 2*lo, "peak separation")
    check(1-hi**2/(2*lo**2) > F("0.47") > F(1, 3)+F(3, 5)*eps, "negative G")
    check(4*hi**3/lo**4 < 5 and 270+40*90**2*rho < 330, "score remainder")
    upper = F(16, 27)*F("1.001")+332*15*eta
    check(5**3 < 15**2 and 330+F(20, 18) < 332 and upper < F(3, 5), "upper")
    h_bound = 3/(F(2, 3)-F(1, 24))
    vmax = 1+h_bound/24
    dmax = F(1, 3)+F(1, 24)
    check(dmax == F(3, 8) and vmax == F(6, 5)
          and (1-2*dmax)/(2*(vmax+2)) > F(1, 32), "conditional increments")
    coarse = h_bound+(64**2+64)*3*(vmax+2)
    check(coarse < 40000 and 24000*eps <= u and F(3, 5)*eps < F(1, 24),
          "localization")
    lower = F(8, 45)-335*rho
    check(330+F(20, 18)+F(96, 27) < 335 and lower > F(3, 25)
          and 5*eps <= u and F(2, 3)-330*15*eta > F(3, 5), "refined localization")
    check(5/lo**2 < 9 and t <= 3*eta and 5*(1+hi) < 11
          and 2*hi/(1-eps) < 3 and (1+11*eps)/(1-3*eps) < 2, "moments")
    check(6*hi*eta < F("0.01") and 10*eps < F("0.01")
          and 8/lo < 9 and 16/lo**2 < 24, "tail derivatives")
    check(12*hi**3*3 < 38 and 9*(hi/(1-eps))**2 < 10, "lower group")
    check(38+(88+60)*eta+(20+225)*eta**3 < 39 and 4+39*eta < 5, "log difference")
    check(1/(1-25*eps) < 2 and 39+250*eta < 40 and 4+40*eta < 5, "exponent")
    check(3*720+80*450*90*eta < 2200 and F(7, 3)/(1-160*eta) < 3, "derivatives")
    check(3*(2200+F(240, 27)) < 6700, "elimination error")
    slope = least-6700*eta
    check(slope == F(8191, 270000) > F(3, 100), "strict comparison")
    print("Rational bounds for n >= 10^12")
    print(f"  s*/epsilon <= {upper} < 3/5")
    print(f"  initial u/s <= {coarse} < 40000")
    print(f"  localized s/u >= {lower} > 3/25")
    print(f"  final coefficient >= {slope} > 3/100")


if __name__ == "__main__":
    finite_checks()
    modal_algebra()
    branch()
    bounds(comparison())
    print("PASS")

