"""Exact, compressed fixed-moment Poisson-binomial density-ratio optimizer.

  python -B fast_moments.py 7/5 89/250
  python -B fast_moments.py 4/3 1e-80 --tau --certificate
  python -B fast_moments.py --verify examples/interior80.json

Rational inputs. Standard library only, Python >=3.10. All quantity comparisons
are certified. The reported decimal interval does not choose the winners.
"""
import argparse
import json
from dataclasses import dataclass
from fractions import Fraction as F
from functools import lru_cache
from math import ceil, comb, factorial, floor
from pathlib import Path

from certmath import Quad, exp_bounds, log_bounds, sqrtq
from grid import derivative_sign, diff, mass_polynomial, select_mixed

ZERO, ONE = Quad(0), Quad(1)


def counters():
    return dict(sturm_nodes=0, derivative_nodes=0, derivative_log_tests=0,
                max_bits=0, comparisons=0, norm_rejections=0,
                largest_equality_expansion=0, full_scores=0, scored=0)


@dataclass(frozen=True, slots=True)
class Law:
    # m=None marks a positive Poisson component a, possibly with h=0.
    t: int
    m: int | None
    h: int
    x: Quad
    y: Quad
    a: Quad

    @property
    def length(self):
        return None if self.m is None else self.t+self.m+self.h

    def check(self, lam, tau):
        m = self.m or 0
        if (self.t + m*self.x + self.h*self.y + self.a).cmp(lam) or (
                self.t + m*self.x**2 + self.h*self.y**2).cmp(tau):
            raise ArithmeticError('moment check')
        if not (self.x.sgn() >= 0 and self.x.cmp(self.y) <= 0 and self.y.cmp(1) < 0):
            raise ArithmeticError('probability check')
        if self.a.sgn() != int(self.m is None):
            raise ArithmeticError('Poisson parameter check')
        if self.length is not None:
            if self.length != self.t+ceil((lam-self.t)**2/(tau-self.t)):
                raise ArithmeticError('finite length check')

    def details(self):
        return {'t':self.t, 'm':self.m, 'h':self.h, 'x':str(self.x),
                'y':str(self.y), 'a':str(self.a), 'length':self.length}


def finite_laws(t, L, Q, H, n, J):
    if H == n:
        yield Law(t,0,n,ZERO,Quad(L/n),ZERO)
        return
    pairs = [(1,n-1)]
    if n > 2 and t+n in J:
        pairs.append((n-1,1))
    for m,h in pairs:
        z = sqrtq((n*Q-L**2)/(m*h))
        x, y = (L-h*z)/n, (L+m*z)/n
        if x.sgn() > 0 and y.cmp(1) < 0:
            yield Law(t,m,h,x,y,ZERO)


def mixed(t, L, Q, h):
    y = sqrtq(Q/h) if h else ZERO
    return Law(t,None,h,ZERO,y,L-h*y)


@dataclass(frozen=True, slots=True)
class Score:
    """The ratio is exp(lam-law.a) * A**N * C. A**N stays symbolic."""
    law: Law
    j: int
    A: Quad
    N: int
    C: Quad

    @property
    def key(self):
        return self.law.t, self.law.m, self.law.h, self.j

    @lru_cache(maxsize=512)
    def log_interval(self, bits):
        """Dyadic bounds on log(ratio) - lam."""
        lo, hi = log_bounds(self.C, bits)
        if self.N:
            a, b = log_bounds(self.A, bits)
            lo += self.N*a
            hi += self.N*b
        x, y = self.law.a.bounds(bits)
        return lo-y, hi-x

    def details(self, lam):
        return dict(self.law.details(), j=self.j,
                    ratio={'exp':str(lam-self.law.a),
                           'base':str(self.A), 'power':self.N, 'factor':str(self.C)})


def build_score(law, j, lam):
    s = j-law.t
    lam_scale = F(factorial(j), 1)/lam**j
    if law.m is None:
        # C_s = [z^s] exp(az) (1+r z)^h with r=y/(1-y).
        # Multiplication of the derivative by (1+r z) gives the recurrence.
        A, N = 1-law.y, law.h
        r, a = law.y/A, law.a
        u, v = ZERO, ONE
        for k in range(s):
            u, v = v, ((a+(N-k)*r)*v+a*r*u)/(k+1)
        C = v*lam_scale
    else:
        if law.m <= 1:
            p, N, b = law.y, law.h, law.x
        else:
            p, N, b = law.x, law.m, law.y
        A, r = 1-p, p/(1-p)
        C = (1-b)*comb(N,s)*(r**s)
        if s and b.sgn():
            C += b*comb(N,s-1)*(r**(s-1))
        C *= lam_scale
    if A.sgn() <= 0 or C.sgn() <= 0:
        raise ArithmeticError('nonpositive central score')
    return Score(law, j, A, N, C)


def equal_algebraic(x, y, Jmax, stats):
    """Only called when the exponential terms agree.

    Scalar norm on a quadratic expression uses the square for rationals.
    Equality passes through this norm even for unrelated quadratic fields.
    """
    if x.N == y.N and x.A.cmp(y.A) == 0:
        return x.C.cmp(y.C) == 0
    if x.N < y.N:
        x,y = y,x
    if y.N > Jmax**2:
        raise ArithmeticError('two distinct large bases at one Poisson intensity')
    r, s = x.A.norm(), y.A.norm()
    if not (0 < r < 1):
        raise ArithmeticError('large base norm check')
    w = y.C.norm()/x.C.norm()
    # r**N == s**M w implies the reduced denominator on the left is
    # no larger than den(s)**M den(w). Make this test with bit lengths.
    low = x.N*(r.denominator.bit_length()-1)
    high = y.N*s.denominator.bit_length()+w.denominator.bit_length()
    if w <= 0 or low >= high:
        stats['norm_rejections'] += 1
        return False
    # The guard bounds BOTH exponents polynomially in the small data.
    stats['largest_equality_expansion'] = max(stats['largest_equality_expansion'],x.N)
    if r**x.N != s**y.N*w:
        stats['norm_rejections'] += 1
        return False
    return (x.C*x.A**x.N).cmp(y.C*y.A**y.N) == 0


def compare(x, y, Jmax, stats):
    stats['comparisons'] += 1
    same_a = x.law.a.cmp(y.law.a) == 0
    if same_a and x.N == y.N and x.A.cmp(y.A) == 0:
        return x.C.cmp(y.C)
    bits = 48
    while True:
        stats['max_bits'] = max(stats['max_bits'], bits)
        xl, xr = x.log_interval(bits)
        yl, yr = y.log_interval(bits)
        if xl > yr:
            return 1
        if xr < yl:
            return -1
        if bits == 48 and same_a and equal_algebraic(x,y,Jmax,stats):
            return 0
        bits *= 2


def _dec(n, digits):
    u,v = divmod(n,10**digits)
    return f'{u}.{v:0{digits}d}'


def enclosure(winner, lam, digits, stats):
    """Outward decimal rounding. Width at most two units of the last digit."""
    if winner.law.h == 0 and winner.law.t == 0:
        return [_dec(10**digits,digits)]*2
    bits = max(48, 4*digits+16)
    while True:
        stats['max_bits'] = max(stats['max_bits'], bits)
        lo, hi = winner.log_interval(bits)
        floor_lam, ceil_lam = Quad(lam).bounds(bits)
        lo += floor_lam
        hi += ceil_lam
        if hi-lo < 1 << (bits-1):
            a = (exp_bounds(lo,bits)[0]*10**digits) >> bits
            b = -((-exp_bounds(hi,bits)[1]*10**digits) >> bits)
            if b-a <= 2:
                return [_dec(a,digits),_dec(b,digits)]
        bits *= 2


def validate(lam, tau):
    k = floor(lam)
    top = k+(lam-k)**2
    if not (lam > 0 and 0 <= tau < lam and tau <= top):
        raise ValueError('infeasible moments or nonpositive variance')
    return top


def generate(lam, tau, stats, records):
    if not tau:
        # One symbolic all-indices winner. Never build a factorial of ceil(lam).
        stats['full_scores'] = 1
        yield build_score(mixed(0,lam,F(0),0),0,lam)
        return
    J = sorted({floor(lam),ceil(lam)})
    for t in range(floor(tau)+1):
        L, Q = lam-t, tau-t
        if not Q:
            base = [mixed(t,L,Q,0)]
            H, n = None, None
            lo, hi = 1, 0
        else:
            H = L*L/Q
            n = ceil(H)
            base = list(finite_laws(t,L,Q,H,n,J))
            lo, hi = floor(Q)+1, n-1
        for law in base:
            law.check(lam,tau)
        stats['full_scores'] += len(J)*(len(base)+max(0,hi-lo+1))
        for j in J:
            for law in base:
                yield build_score(law,j,lam)
            if Q:
                keep, record = select_mixed(L,Q,j-t,lo,hi,stats)
                records.append(dict(record, t=t, j=j, H=str(H), h=keep))
                for h in keep:
                    law = mixed(t,L,Q,h)
                    law.check(lam,tau)
                    yield build_score(law,j,lam)


def single_low(t,L,Q):
    """D1 vector A(L,Q), with t deterministic successes."""
    H = L**2/Q
    n = ceil(H)
    if n == H:
        return Law(t,0,n,ZERO,Quad(L/n),ZERO)
    r = sqrtq((n*Q-L**2)/(n-1))
    return Law(t,1,n-1,(L-(n-1)*r)/n,(L+r)/n,ZERO)


def d1_extras(lam,tau,j):
    k,K = floor(lam),ceil(lam)
    if k == K:
        return
    if j == k:
        if tau > k:
            yield single_low(k,lam-k,tau-k)
        t = floor(tau)
        if t:
            q = tau-t
            if not q:
                yield mixed(t,lam-t,q,0)
            elif t < k and q < (lam-k)**2:
                yield mixed(t,lam-t,q,1)
        return
    if ceil(lam**2/tau) > K:
        yield single_low(0,lam,tau)
        return
    # Success probabilities are the complements of the nonzero failure
    # probabilities, padded with deterministic successes to length K.
    fail = single_low(0,K-lam,K-2*lam+tau)
    t = K-fail.length
    if fail.m == 0:
        yield Law(t,0,fail.h,ZERO,1-fail.y,ZERO)
    else:
        yield Law(t,fail.h,1,1-fail.y,1-fail.x,ZERO)


def generate_d1(lam,tau,stats,records):
    """Optional D1 refinement. The base generator is independent of this one."""
    if not tau:
        yield from generate(lam,tau,stats,records)
        return
    H = lam**2/tau
    lo,hi = floor(tau)+1,ceil(H)-1
    for j in sorted({floor(lam),ceil(lam)}):
        for law in d1_extras(lam,tau,j):
            law.check(lam,tau)
            stats['full_scores'] += 1
            yield build_score(law,j,lam)
        stats['full_scores'] += max(0,hi-lo+1)
        keep,record = select_mixed(lam,tau,j,lo,hi,stats)
        records.append(dict(record,t=0,j=j,H=str(H),h=keep))
        for h in keep:
            law = mixed(0,lam,tau,h)
            law.check(lam,tau)
            yield build_score(law,j,lam)


def small_peak(lam,tau,lo,hi,stats):
    """F5 for 1<lambda<=2, j=2. No Sturm chain is used."""
    if lo > hi:
        return [], {}
    if lo == hi or tau >= 1:
        return [lo], {'reason':'singleton_or_decreasing'}
    p = mass_polynomial(lam,tau,2)
    dp = diff(p)
    def f(h):
        return derivative_sign(p,dp,tau,2,h,stats)
    if f(lo) < 0:
        return [lo], {'reason':'negative_at_left'}
    if f(hi) > 0:
        return [hi], {'reason':'positive_at_right'}
    while hi-lo > 1:
        m = (lo+hi)//2
        if f(m) > 0:
            lo = m
        else:
            hi = m
    return [lo,hi], {'reason':'unimodal','bracket_signs':[1,-1]}


def generate_small(lam,tau,stats,records):
    """F5 four-score list for lambda<=2, independent of D1."""
    if lam > 2:
        raise ValueError('--small requires mean at most 2')
    if not tau:
        yield from generate(lam,tau,stats,records)
        return
    if lam < 2:
        if tau == lam**2:
            law = Law(0,0,1,ZERO,Quad(lam),ZERO)
        elif tau < 1:
            law = mixed(0,lam,tau,1)
        elif tau == 1:
            law = mixed(1,lam-1,F(0),0)
        else:
            law = single_low(1,lam-1,tau-1)
        stats['full_scores'] += 1
        law.check(lam,tau)
        yield build_score(law,1,lam)
    if lam <= 1:
        return
    if tau == 1+(lam-1)**2:
        law = Law(1,0,1,ZERO,Quad(lam-1),ZERO)
    else:
        law = single_low(0,lam,tau)
    law.check(lam,tau)
    yield build_score(law,2,lam)
    H = lam**2/tau
    lo,hi = floor(tau)+1,ceil(H)-1
    stats['full_scores'] += 1+max(0,hi-lo+1)
    keep,record = small_peak(lam,tau,lo,hi,stats)
    records.append(dict(record,t=0,j=2,s=2,H=str(H),domain=[lo,hi],h=keep))
    for h in keep:
        law = mixed(0,lam,tau,h)
        law.check(lam,tau)
        yield build_score(law,2,lam)


def finite_status(winners, feasible, strict):
    if not feasible:
        return {'status':'infeasible'}
    lengths = [w.law.length for w in winners if w.law.length is not None
               and (not strict or w.law.t == 0)]
    if lengths:
        return {'status':'attained', 'min_trials':min(lengths)}
    return {'status':'supremum_only'}


def solve(mean, variance, digits=16, refined=False, small=False):
    lam, v = F(mean), F(variance)
    tau = lam-v
    top = validate(lam,tau)
    if digits < 1:
        raise ValueError('expected a positive number of decimal places')
    Jmax = ceil(lam)
    stats, records, winners = counters(), [], []
    if refined and small:
        raise ValueError('choose either D1 or F5')
    generator = generate_small if small else generate_d1 if refined else generate
    for item in generator(lam,tau,stats,records):
        stats['scored'] += 1
        s = compare(item,winners[0],Jmax,stats) if winners else 1
        if s > 0:
            winners = [item]
        elif s == 0:
            winners.append(item)
    if not winners:
        raise ArithmeticError('empty candidate list')
    if refined and stats['scored'] > 10*Jmax:
        raise ArithmeticError('D1 candidate count')
    if small and stats['scored'] > 4:
        raise ArithmeticError('F5 candidate count')
    # Complete the central-index list for either exceptional integral-mean
    # tie pattern. D1 further rules both out for global winners if tau>0.
    details = []
    for item in winners:
        law = item.law
        entry = item.details(lam)
        if not tau:
            entry['j'] = 'all_nonnegative_integers'
        details.append(entry)
        if lam == Jmax and law.t == 0 and law.m == 0:
            other = build_score(law,Jmax+1,lam)
            if compare(item,other,Jmax,stats) != 0:
                raise ArithmeticError('adjacent tie check')
            details.append(other.details(lam))
        if lam == Jmax and law.t > 0 and law.h == 0:
            other = build_score(law,Jmax-1,lam)
            if compare(item,other,Jmax,stats) != 0:
                raise ArithmeticError('shifted tie check')
            details.append(other.details(lam))
    details.sort(key=lambda w:(w['t'],w['j'],w['h']))
    strict = not (floor(lam) >= 1 and tau == top)
    result = {'mode':'F5' if small else 'D1' if refined else 'C1',
              'mean':str(lam), 'variance':str(v), 'tau':str(tau), 'digits':digits,
              'F_interval':enclosure(winners[0],lam,digits,stats),
              'winners':details,
              'finite':finite_status(winners, bool(tau), False),
              'strict_finite':finite_status(winners, bool(tau) and strict, True),
              'strict_closure':('infeasible' if not strict else
                                'attained' if any(x.law.t == 0 for x in winners)
                                else 'supremum_only'),
              'counts':stats, 'branches':records}
    return result


def verify(record):
    """Recompute the deterministic certificate, rejecting any mismatched field."""
    if not isinstance(record,dict):
        raise ValueError('expected a JSON object for the certificate')
    if not all(isinstance(record.get(k),str) for k in ('mean','variance')):
        raise ValueError('expected strings for mean and variance')
    if type(record.get('digits')) is not int or record['digits'] < 1:
        raise ValueError('expected a positive integer for digits')
    if record.get('mode') not in ('C1','D1','F5'):
        raise ValueError('unknown certificate mode')
    expected = solve(record['mean'], record['variance'], record['digits'],
                     record['mode']=='D1',record['mode']=='F5')
    if json.dumps(record,sort_keys=True) != json.dumps(expected,sort_keys=True):
        raise ValueError('certificate mismatch')
    return True


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mean',nargs='?')
    parser.add_argument('second',nargs='?',help='variance, or tau with --tau')
    parser.add_argument('--tau',action='store_true',help='second argument is mean - variance')
    parser.add_argument('--digits',type=int,default=16)
    parser.add_argument('--certificate',action='store_true',help='include branch records')
    methods = parser.add_mutually_exclusive_group()
    methods.add_argument('--refined',action='store_true',help='use the smaller D1 list')
    methods.add_argument('--small',action='store_true',help='F5, mean <= 2, at most four scores')
    parser.add_argument('--verify',type=Path,help='recompute complete JSON certificate')
    args = parser.parse_args()
    try:
        if args.verify:
            verify(json.loads(args.verify.read_text(encoding='utf-8-sig')))
            print('certificate verified')
            return
        if not args.mean or not args.second:
            parser.error('expected mean and second argument')
        lam, b = F(args.mean), F(args.second)
        result = solve(lam,lam-b if args.tau else b,args.digits,args.refined,args.small)
        if not args.certificate:
            del result['branches']
        print(json.dumps(result, indent=2))
    except (ValueError, ZeroDivisionError, KeyError, OSError) as exc:
        parser.error(str(exc))


if __name__ == '__main__':
    main()
