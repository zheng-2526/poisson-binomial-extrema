"""Finite interval certificate. Decimal arithmetic only proposes stationary points.
Every acceptance test uses integers, exact rational numbers or outward enclosures.
The tabulated integers only propose the switch locations.
"""

import sys
from pathlib import Path
from decimal import localcontext
from math import factorial

sys.path.insert(0, str(Path(__file__).resolve().parent))
from enclosure import Box, Q, D, point, hull, join, SCALE, self_checks


def lag(n, y):
    # Let P_j=L_j(-y/n) for j=0,...,n, using standard Laguerre notation.
    # T_j=j(P_j/P_{j-1}-1) and its first two derivatives with respect to y.
    one = point(1) if type(y) is Box else D(1)
    v = y / n
    t = v
    dt = one / n
    ddt = 0 * one
    p = one
    r = ry = 0 * one
    for j in range(1, n + 1):
        h = j + t
        p = p * (h / j)
        a = dt / h
        r += a
        ry += ddt / h - a * a
        if j < n:
            w = j / h
            w2 = w * w
            t, dt, ddt = v + t * w, one / n + w2 * dt, w2 * (ddt - 2 * a * dt)
    return p, r, ry


def data(alpha, t, x, d, obj):
    # H=alpha*p*R-b*d. Derivatives at fixed x (H_a) or fixed alpha (H_x).
    b = (1 + t * alpha) / 2
    p = 1 - b * t * x
    y = x * x * b * (1 - b) / d
    P, r, ry = obj(y)
    H = alpha * p * r - b * d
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
    return b, p, P, H, Ha, Hx


def uv(alpha, t, x, d, b, Ha, Hx):
    ax = -Hx / Ha
    U = (1 - x * b * b / alpha) / d
    V = (b * b / alpha - x * b * (1 - b) * ax / (alpha * alpha) - t * U) / d
    return U, V


def Vx(t, x, d, alpha, b, p, r, ry, Ha, Hx, V):
    # x derivative of V, differentiating the alpha equation twice.
    ax = -Hx / Ha
    bx = t * ax / 2
    px = -t * (b + x * bx)
    pxx = -2 * t * bx  # with a_xx set to 0
    w = b * (1 - b)
    wx = bx * (1 - 2 * b)
    y = x * x * w / d
    yx = (2 * x * w + x * x * wx + t * y) / d
    yxx = (2 * w + 4 * x * wx - 2 * x * x * bx * bx + 2 * t * yx) / d
    ryy = (r - 1) / (y * y) - (1 / y + t + 2 * r) * ry
    rx = ry * yx
    rxx = ryy * yx * yx + ry * yxx
    raw = (
        2 * ax * (px * r + p * rx)
        + alpha * (pxx * r + 2 * px * rx + p * rxx)
        + 2 * t * bx
    )
    axx = -raw / Ha
    ga = (t * t - 1 / (alpha * alpha)) / 4
    gx = ga * ax
    gxx = ga * axx + ax * ax / (2 * alpha * alpha * alpha)
    Vx = (2 * gx + x * gxx + 2 * t * V) / d
    return Vx


def propose(n, d):
    if n == 1:
        return d, D(1), D(1)
    t = D(1) / n
    x = n * (1 - d)
    a = D(".55")
    for i in range(9):
        b, p, f, h, g, _ = data(a, t, x, d, lambda y: lag(n, y))
        if i != 8:
            a -= h / g
    return p, f, n * (1 - x * b * b / a) / d, a


CENTERS = (
    61807655884824818664775382720465048763874220035024788043884272349686804267176283697541566566289261,
    73656645050670185554156599796110186679412101568648533699659561433510066845525159223553983646490068,
    80197572021501684845566434704569333832754180002082202241660041666553070539945455827036791320230120,
    84155030571009659966258654420870908040743840887829949667410846515761880084868420377681944388597337,
    86798044122587491446319338588839231479769171435556118074952521804361616490090140819751773870477254,
    88686578373035420702536463998757505520394068291459449856663074600271115556119857752249092543251681,
    90102892785725483436420442923005112691532041387969720215822104390807291488144879003116979303169728,
    91204261648969819466044199829617696689497848326871565806145953882142788924174318461664572347502153,
    92085160210221864483022219397781192376923398243299314818221315063754488463236294890211089326187995,
    92805735535411628384144557340007805481171813172832603875474223360940461886613854600457025793718711,
    93406089978102990592985483929027249690184457749156827022289296444889950287577405808770158348362030,
    93913985281993666427055864566605211024482495507094181552750514518334901959695375803617584980709987,
    94349248729528309018003007701864363810497072155739979807798483147182461876441515040098501098148560,
    94726417957310211246300053926839174915511135400158416776065784918234190932932830502936435230492939,
    95056394265805429484005695740959652819513933021115585357280762100573088698910004414214074175780265,
    95347512451359196603251188963510791690851883897686030555210270934933853317143145386743827606031852,
    95606253997480723421675294574874230099037305282332534240099785524579866404496675338352994033264662,
    95837735003562976929581511547615817253068484326688368601042376254829586106995325873396746101191133,
    96046047694453173836697773655392863353985052816287524960366181968662867296266188397336720026389548,
    96234504323190096765958037145660556435635560859835404366416816131312010240291321700990130563130863,
    96405814529761323985061903562894914444440528212533107814891996527120027696810009602933203320585457,
    96562216413545592865860526392691409049418599781195259685924388528405229263390374773886881680255042,
    96705574823623500613753204143592441904486435197410970388722407718786775977357838089479046376228060,
    96837456048972312387094220659778942111922640780800253879698320589166513288822688261697619185552931,
)


def solve(n, d, third=False):
    if third and n == 1:
        return point(0)
    if n == 1:
        return d, point(1), point(1), point(0)
    assert d.inside(0, 1)
    x = n * (1 - d)
    t = point(1) / n
    cent = int(propose(n, d.mid())[3] * SCALE)

    def inspect(a):
        return data(a, t, x, d, lambda y: lag(n, y))

    for fac in [2, 4, 8, 16, 64, 256, 1024]:
        w = fac * (n * (d.hi - d.lo) + (1 << 36))
        a = Box(cent - w, cent + w)
        assert a.inside(0, n)
        if inspect(a.left())[3].hi < 0 < inspect(a.right())[3].lo:
            break
    else:
        raise ValueError("failed alpha proposal", n, d)
    b, p, f, _, Ha, Hx = inspect(a)
    assert Ha.lo > 0
    u, v = uv(a, t, x, d, b, Ha, Hx)
    if third:
        _, r, ry = lag(n, x * x * b * (1 - b) / d)
        return -(n**3) * Vx(t, x, d, a, b, p, r, ry, Ha, Hx, v)
    return p, f, n * u, n * n * v


def exponent(t):
    # Certified positive exponential after argument reduction by 128.
    assert t.inside(0, 2)
    u = t / 128
    a = point(1)
    for j in range(60, 0, -1):
        a = 1 + a * u / j
    return (a + hull(0, Q(2, 64**61 * factorial(61)))) ** 128


def gap(k, d):
    p, f, _, _ = solve(k, d)
    q, g, _, _ = solve(k + 1, d)
    t = (k + 1) * q - k * p
    return exponent(t) * g * d * (k * p / ((k + 1) * q)) ** k - q * f


def isolate(k):
    unit = 10**98
    cent = CENTERS[k - 1]
    l = Q(cent - 1, unit)
    r = Q(cent + 2, unit)
    if k == 1:
        a, b = Q(3, 5), Q(5, 8)
    elif k == 2:
        a, b = Q(5, 8), 1 - Q(11, 60)
    else:
        a, b = 1 - Q(33, 40 * k), 1 - Q(11, 20 * (k + 1))
    assert a < l < r < b and gap(k, point(l)).hi < 0 < gap(k, point(r)).lo, k
    if k == 1:
        assert (
            Q(618076558848248186647753, 10**24)
            < l
            < r
            < Q(618076558848248186647754, 10**24)
        )
    else:
        assert (
            k * (1 - r) >= Q(1, 2)
            and (k + 1) * (1 - l) <= Q(4, 5)
            and 1 - l <= Q(27, 100)
        )
    return hull(l, r)


def slope(k, d):
    return solve(k + 1, d)[2] - solve(k, d)[2]


def curvature(k, d):
    return solve(k + 1, d)[3] - solve(k, d)[3]


def zbox():
    # Independently identify z on a decimal grid, then certify both signs.
    def V(z):
        t = z * z / 4
        a = 1 - 2 * z + 4 * 55
        for j in range(55, 0, -1):
            a = 1 - 2 * z + 4 * (j - 1) + a * t / (j * j)
        return a

    N = 10**95
    q = 78997842134356795815663961814509187109362928468687470872554377795031202395000764703307692245325
    low = Q(q - 1, N)
    high = Q(q + 2, N)
    assert 0 < low < high < 1
    # Twice V; first omitted absolute term < 225*(1/4)^56/(56!)^2.
    err = Q(450, 4**56 * factorial(56) ** 2)
    assert V(point(low)).lo > 0 > (V(point(high)) + err).hi
    z = hull(low, high)
    assert z.inside(Q(78997842134356795815, 10**20), Q(78997842134356795816, 10**20))
    return z


def bands(k, dk, L, a):
    c = point(1) / (1000 * k**5)
    l, r = dk - c, dk + c
    strips = 128 if k == 1 else 8 if k <= 3 else 1
    mesh = [l.lo + (r.hi - l.lo) * i // strips for i in range(strips + 1)]
    assert mesh[0] == l.lo and mesh[-1] == r.hi
    H = join([curvature(k, Box(x, y)) for x, y in zip(mesh, mesh[1:])])
    assert (H / k).inside(".632", 2), (k, H / k)
    U = join([slope(k, l), slope(k, r)])
    assert U.inside(".31", ".6")
    V = k * (U - L)
    W = k * (V - Q(1, 6))
    assert W.lo > 0 if k <= 3 else W.hi < 0
    R = H / (2 * U)
    assert (R / k).inside(1, Q(5, 3)) and ((a - (R - k)) * k).inside(0, ".6"), (
        k,
        R / k,
        R - k,
    )
    return U, V, W, H / k, R / k, R - k


def criterion(cent, L, x):
    v = point(x)
    return 7 * slope(7, cent[7] - v / 7**5) - 6 * slope(6, cent[6] + v / 6**5) - L


def precision(cent, L):
    m = 9987843310216587238823
    for a in [0, Q(1, 1024), Q(m, 10**25), Q(m + 1, 10**25), Q(1, 1000)]:
        y = criterion(cent, L, a)
        print("F", a, "scaled 10^32", y.digits(32))
        if a == Q(m, 10**25):
            assert y.digits(32) == (34842, 34843)
        if a == Q(m + 1, 10**25):
            assert y.digits(32) == (-26074, -26073)
        assert y.lo > 0 if a <= Q(m, 10**25) else y.hi < 0
    N = 10**82
    w = 9987843310216587238823571981121851795253415836836776278812222147747548096586351
    p = criterion(cent, L, Q(w, N))
    q = criterion(cent, L, Q(w + 1, N))
    assert p.lo > 0 > q.hi
    print("10^82 Lambda* strictly between", w, w + 1)
    print("corresponding F bounds x10^89:", p.digits(89), q.digits(89))


def ranges(k, d, segments):
    c = point(1) / (1000 * k**5)
    u, v = (d - c).lo, (d + c).hi
    mesh = [u + i * (v - u) // segments for i in range(segments + 1)]
    values = []
    for m, n in zip(mesh, mesh[1:]):
        x = Box(m, n)
        values.append((solve(k + 1, x, True) - solve(k, x, True)) / (k * k))
    return join(values)


def main():
    self_checks()
    z = zbox()
    print("z x10^90", z.digits(90))
    L = 1 / (4 * z)
    from locator import coefficients

    a, beta = coefficients(z)
    cent = {}
    print("k | d_k lower x10^36 | scaled curvature | scaled third derivative | C")
    print("All interval columns x10^12")
    prev = None
    margins = [[] for _ in range(7)]
    for k in range(1, 17):
        cent[k] = dk = isolate(k)
        row = bands(k, dk, L, a)
        C = k * k * (row[5] - a - beta / k)
        assert C.inside("-.43", "-.17"), (k, C)
        m = 128 if k == 1 else 16 if k <= 5 else 1
        D = ranges(k, dk, m)
        assert D.inside("-2.17", "-2.09") if k == 1 else D.inside(".55", ".83")
        row += (D,)
        if k > 1:
            for j in range(7):
                direction = (
                    -1 if (j == 1 and k >= 7) or j == 5 or (j == 6 and k <= 5) else 1
                )
                diff = direction * (prev[j] - row[j])
                if j == 1 and k == 7:
                    print("v7-v6 lower bound x10^12 at 1/1000", diff.digits(12)[0])
                    continue
                assert diff.lo > 0, (k, j, prev[j], row[j])
                margins[j].append(diff.digits(12)[0])
        print(k, dk.digits(36)[0], row[3], row[6], C)
        prev = row
    print(
        "Directed minima x10^12 for u, v (except 6 vs 7), w, h, R/k, R-k, D:",
        [min(a) for a in margins],
    )
    precision(cent, L)
    print(
        "PASS: finite comparisons up to 16, critical pair checked by signed endpoints."
    )


if __name__ == "__main__":
    with localcontext() as ctx:
        ctx.prec = 155
        main()
