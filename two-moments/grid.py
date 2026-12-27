"""Certified search on h -> y=sqrt(Q/h), with integer polynomial arithmetic."""
from fractions import Fraction as F
from math import gcd, lcm

from certmath import Quad, sqrtq, sign, surd_sign, log_bounds


# Low-to-high coefficient lists. Trimming is required after cancellation.
def trim(a):
    a = list(a)
    while a and not a[-1]:
        a.pop()
    return a


def add(*args):
    out = [0]*max(map(len, args))
    for a in args:
        for i, x in enumerate(a):
            out[i] += x
    return trim(out)


def mul(a, b):
    out = [0]*(len(a)+len(b))
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                out[i+j] += x*y
    return trim(out)


def diff(a):
    return [k*a[k] for k in range(1, len(a))]


def prim(a):
    if not a:
        return []
    g = gcd(*a)
    return [x//g for x in a]


def _remainder(a, b):
    """Positive multiple of the polynomial remainder over the rationals."""
    while len(a) >= len(b):
        z = a[-1]*sign(b[-1])
        a = [abs(b[-1])*x for x in a]
        k = len(a)-len(b)
        for i, x in enumerate(b):
            a[k+i] -= z*x
        a = prim(trim(a))
    return a


def sturm(p):
    if not p:
        raise ArithmeticError('zero cutting polynomial')
    seq = [prim(p)]
    if len(p) > 1:
        seq.append(prim(diff(p)))
        while True:
            a = _remainder(seq[-2], seq[-1])
            if not a:
                break
            seq.append([-x for x in a])
    return seq


def _surd_pair(p, q):
    """Integers a,b,D with p(sqrt(q))=(a+b sqrt(q))/D."""
    n, d = q.numerator, q.denominator
    a = b = 0
    scale = 1
    for i in reversed(range((len(p)+1)//2)):
        a = a*n + p[2*i]*scale
        b = b*n
        if 2*i+1 < len(p):
            b += p[2*i+1]*scale
        scale *= d
    return a, b, scale//d if p else 1


def polynomial_sign(p, q):
    a, b, _ = _surd_pair(p, q)
    if not b:
        return sign(a)
    # Avoid creating many normalized fractions during Sturm evaluations.
    n, d = q.numerator, q.denominator
    return surd_sign(a*d, b, n*d)


def evaluate(p, q):
    a, b, d = _surd_pair(p, q)
    return (a+b*sqrtq(q))/d


def variations(seq, q):
    """Sturm variations just left/right of sqrt(q)."""
    left = right = prev_l = prev_r = 0
    for p in seq:
        s = polynomial_sign(p, q)
        parity = 1
        while not s:
            p = diff(p)
            if not p:
                raise ArithmeticError('zero Sturm member')
            parity = -parity
            s = polynomial_sign(p, q)
        left += prev_l*parity*s < 0
        right += prev_r*s < 0
        prev_l, prev_r = parity*s, s
    return left, right


def mass_polynomial(L, Q, s):
    """Positive scalar multiple of P_s. Clear common denominators at each degree."""
    d = lcm(L.denominator, Q.denominator)
    l, q = int(L*d), int(Q*d)
    p0, p1 = [1], [l+q, -l]
    if s == 0:
        return p0
    for k in range(1, s):
        # Here p0=d**(k-1) P_{k-1}, p1=d**k P_k.
        p0, p1 = p1, add(mul([l+q, -l-k*d], p1),
                        mul([-k*d*q, k*d*(l+q), -k*d*l], p0))
    return prim(p1)


def cut_polynomial(p, Q, s):
    """Positive scalar multiple of T. 2s+1 coefficient cancels identically."""
    d, q = Q.denominator, Q.numerator
    v, w = diff(p), diff(diff(p))
    a = mul([q-3*s*d, 2*s*d], mul(p, p))
    b = add(mul([3], mul(p, v)), mul([0,1], mul(p, w)),
            mul([0,-1], mul(v, v)))
    T = prim(add(a, mul([-d,2*d,-d], b)))
    if not T or len(T) > 2*s+1:
        raise ArithmeticError('cut polynomial degree')
    return T


def monotone_grid(T, Q, lo, hi, stats):
    """Cover [lo,hi] on the integer grid by at most 1+deg T blocks.
    Each block has no root in its open real interval, for y=sqrt(Q/h).
    A root at an integer belongs to both adjacent closed blocks.
    A gap containing roots is crossed by no block.
    """
    if lo == hi:
        return [(lo,hi)]
    seq = sturm(T)
    cache = {}

    def node(h):
        if h not in cache:
            q = Q/h
            cache[h] = (*variations(seq, q), polynomial_sign(T, q) == 0)
            stats['sturm_nodes'] += 1
        return cache[h]

    def count(i, j):
        # y(j)<y(i). Endpoints excluded even when T has multiple roots.
        return node(j)[1]-node(i)[0]

    stack = [(lo, hi)]
    cuts = []
    while stack:
        i, j = stack.pop()
        if count(i, j) == 0:
            continue
        if j == i+1:
            cuts.append((i,j))
            continue
        k = (i+j)//2
        if node(k)[2]:
            cuts.append((k,k))
        stack.extend(((i,k),(k,j)))
    if len(cuts) >= len(T):
        raise ArithmeticError('too many real roots')
    out = []
    a = lo
    for i, j in sorted(cuts):
        out.append((a,i))
        a = j
    out.append((a,hi))
    return out


def derivative_sign(p, dp, Q, s, h, stats):
    """Sign of d log B_s/dh. P_s>0 at these nodes."""
    stats['derivative_nodes'] += 1
    q = Q/h
    y = sqrtq(q)
    c = (s/(1-y) + evaluate(dp,q)/evaluate(p,q))/Q
    # f=2 u^3 (sum_{k>=1} [2k/(2k+1)] u^{2k-2} - R), u=y/(2-y).
    # The first two terms often settle very small y with no huge cancellation.
    z = (y/(2-y))**2
    gap = (2-y)**3*c/4 - F(2,3) - F(4,5)*z
    if gap.sgn() <= 0:
        return 1
    if (gap*(1-z)-z*z).sgn() >= 0:
        return -1
    # Remaining form is log(algebraic) + algebraic, necessarily nonzero.
    b = (y*(2-y)/(1-y) - y**3*c)/2
    bits = 48
    while True:
        stats['max_bits'] = max(stats['max_bits'], bits)
        stats['derivative_log_tests'] += 1
        lo, hi = log_bounds(1-y, bits)
        l, r = b.bounds(bits)
        if lo+l > 0:
            return 1
        if hi+r < 0:
            return -1
        bits *= 2


def select_mixed(L, Q, s, lo, hi, stats):
    """All branch maxima are retained. Return ordered node list and proof record."""
    record = {'s':s, 'domain':[lo,hi], 'blocks':[]}
    if lo > hi:
        return [], record
    if s == 0:
        record['reason'] = 'increasing'
        return [hi], record
    chosen = set(range(lo, min(hi+1,s)))
    a = max(lo,s)
    if a <= hi:
        if hi-a <= 1:
            # Short block: no monotonicity claim or polynomial work needed.
            chosen.update((a,hi))
            record['reason'] = 'short'
        else:
            p = mass_polynomial(L,Q,s)
            dp = diff(p)
            T = cut_polynomial(p,Q,s)
            record['degree'] = len(T)-1
            cache = {}

            def f(h):
                if h not in cache:
                    cache[h] = derivative_sign(p,dp,Q,s,h,stats)
                return cache[h]

            for i,j in monotone_grid(T,Q,a,hi,stats):
                block = {'interval':[i,j]}
                if j-i <= 1:
                    keep = [i,j]
                elif f(i) == f(j):
                    keep = [j if f(i)>0 else i]
                elif f(i) < 0:
                    keep = [i,j]  # possible minimum
                else:
                    l, r = i,j
                    while r-l > 1:
                        mid = (l+r)//2
                        if f(mid) > 0:
                            l = mid
                        else:
                            r = mid
                    keep = [l,r]
                block['retain'] = sorted(set(keep))
                if j-i > 1:
                    block['end_signs'] = [f(i),f(j)]
                    if f(i) > f(j):
                        block['bracket_signs'] = [f(keep[0]),f(keep[-1])]
                chosen.update(keep)
                record['blocks'].append(block)
    if len(chosen) > 5*s+1:
        raise ArithmeticError('retained node bound')
    return sorted(chosen), record
