"""Whole-list interval oracle for small and medium exact cross-checks.

Reconstructs C1 independently of fast_moments.py, grid.py and certmath.py.
Full binomial powers, positive Taylor series and direct convolution are used.
An inconclusive overlap is reported, never declared a proven tie.
"""
from fractions import Fraction as F
from math import ceil, factorial, floor

from check_giant import Box, require


def power(x,n):
    p = Box.value(1)
    while n:
        if n%2:
            p = p*x
        n //= 2
        if n:
            x = x*x
    return p


def exp_positive(x):
    count = 0
    while x.hi > Box.scale:
        count += 1
        x = x/2
    require(x.lo >= 0, 'expected nonnegative exponential argument')
    term = total = Box.value(1)
    for i in range(1,100):
        term = term*x/i
        total += term
        if term.hi <= 1:
            break
    total = Box(total.lo,(total+term).hi)
    for _ in range(count):
        total *= total
    return total


def binomial(n,p,k):
    out = [power(1-p,n)]
    for i in range(1,k+1):
        if i <= n:
            out.append(out[-1]*p*(n-i+1)/((1-p)*i))
        else:
            out.append(Box.value(0))
    return out


def poisson(a,k):
    out = [Box.value(1)]
    for i in range(1,k+1):
        out.append(out[-1]*a/i)
    return out


def enumerate_groups(L,Q,t,central):
    zero = Box.value(0)
    if Q == 0:
        yield (None,0,zero,zero,Box.value(L),Box.value(t))
        return
    n = ceil(L*L/Q)
    if n*Q == L*L:
        yield (0,n,zero,Box.value(L/n),zero,Box.value(t+L))
    else:
        D = n*Q-L*L
        for m in sorted({1,n-1}):
            if m > 1 and n+t not in central:
                continue
            h = n-m
            # Exact endpoint tests by rational squaring.
            if L*L <= h*D/m or (n-L)**2 <= m*D/h:
                continue
            x = (L-Box.root(h*D/m))/n
            y = (L+Box.root(m*D/h))/n
            yield (m,h,x,y,zero,Box.value(t+L))
    h = floor(Q)+1
    while h*Q < L*L:
        y, a = Box.root(Q/h), L-Box.root(h*Q)
        yield (None,h,zero,y,a,Box.value(t)+Box.root(h*Q))
        h += 1


def oracle(lam,tau,scale_digits=76):
    lam,tau = F(lam),F(tau)
    Box.scale = 10**scale_digits
    J = sorted({floor(lam),ceil(lam)})
    scores = {}
    full_exp = exp_positive(Box.value(lam))
    for t in range(floor(tau)+1):
        s = max(J)-t
        for m,h,x,y,a,exponent in enumerate_groups(lam-t,tau-t,t,J):
            factor = full_exp if m is not None else exp_positive(exponent)
            left = poisson(a,s) if m is None else binomial(m,x,s)
            right = binomial(h,y,s)
            for j in J:
                u = sum((left[r]*right[j-t-r] for r in range(j-t+1)),Box.value(0))
                result = factor*u*(F(factorial(j))/lam**j)
                scores[t,m,h,j] = result
    best_lower = max(x.lo for x in scores.values())
    return {k:v for k,v in scores.items() if v.hi >= best_lower}, scores


def crosscheck(result):
    lam,tau = F(result['mean']), F(result['tau'])
    overlap, scores = oracle(lam,tau)
    if tau == 0:
        require(len(result['winners']) == 1 and result['winners'][0]['j']=='all_nonnegative_integers',
                'pure Poisson tie')
        require(result['counts']['full_scores'] == 1, 'pure Poisson score count')
        return len(scores)
    require(result['counts']['full_scores'] == len(scores), 'C1 score count')
    require(len(overlap) == 1, f'oracle overlap in {lam=}, {tau=}, {list(overlap)}')
    got = [(q['t'],q['m'],q['h'],q['j']) for q in result['winners']]
    require(got == list(overlap), f'wrong winner in {lam=}, {tau=}, {got=}')
    lo,hi = map(F,result['F_interval'])
    v, = overlap.values()
    require(lo*Box.scale<=v.lo and v.hi<=hi*Box.scale, 'bad output enclosure')
    # Check every individual (t,j) mixed branch, including losing branches.
    for part in result['branches']:
        t,j = part['t'],part['j']
        pool = {k[2]:x for k,x in scores.items() if k[0]==t and k[1] is None and k[3]==j}
        if pool:
            best = max(x.lo for x in pool.values())
            possible = {h for h,x in pool.items() if x.hi>=best}
            require(possible <= set(part['h']), f'lost mixed optimum: {part}, {possible}')
    return len(scores)
