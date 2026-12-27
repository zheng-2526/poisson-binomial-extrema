"""Independent integer-interval checker for the interior giant-h family.

No imports from the optimizer. A proof uses monotonic derivative tests specific
to 5/4 <= lambda <= 13/10, 0 < tau <= 1/100 and the two central indices 1,2.
There is no hidden search over h and no logarithm call.

With --certificate, check the mathematical claims in an optimizer record.
For metadata, branch lists and counters use fast_moments.py --verify FILE.
"""
import argparse
import json
from fractions import Fraction as F
from math import ceil, isqrt
from pathlib import Path


def require(flag, name):
    if not flag:
        raise ArithmeticError(name)


class Box:
    """Closed intervals in units of 1/scale."""
    scale = 1

    def __init__(self, a, b):
        if a > b:
            raise ArithmeticError('inverted interval')
        self.lo, self.hi = a,b

    @classmethod
    def value(cls, x):
        if isinstance(x,cls):
            return x
        f = F(x)*cls.scale
        return cls(f.numerator//f.denominator,-((-f.numerator)//f.denominator))

    @classmethod
    def root(cls, x):
        a = isqrt((x.numerator*cls.scale**2)//x.denominator)
        return cls(a,a+1)

    def __add__(self, x):
        x = self.value(x)
        return Box(self.lo+x.lo,self.hi+x.hi)

    __radd__ = __add__

    def __neg__(self):
        return Box(-self.hi,-self.lo)

    def __sub__(self,x):
        return self+(-x)

    def __rsub__(self,x):
        return (-self)+x

    def __mul__(self, x):
        if isinstance(x,int) and x >= 0:
            return Box(self.lo*x,self.hi*x)
        x = self.value(x)
        a = [i*j for i in (self.lo,self.hi) for j in (x.lo,x.hi)]
        return Box(min(a)//self.scale, -((-max(a))//self.scale))

    __rmul__ = __mul__

    def __truediv__(self,x):
        x = self.value(x)
        require(x.lo>0, 'nonpositive interval denominator')
        q = self.scale**2
        return self*Box(q//x.hi,-((-q)//x.lo))

    def __rtruediv__(self,x):
        return self.value(x)/self


def tail(y):
    """E(y) = sum y^r/(r+2), r>=0, for 0 <= y < 1."""
    require(0 <= y.lo and y.hi < Box.scale, 'E argument')
    ypow = Box.value(1)
    s = Box.value(0)
    for r in range(16):
        s += ypow/(r+2)
        ypow *= y
    return Box(s.lo, (s+ypow/(1-y)).hi)


def negative_exp(x):
    require(0 <= x.lo <= x.hi <= Box.scale, 'exponent bound')
    term = s = Box.value(1)
    for r in range(1,7):
        term = -term*x/r
        s += term
    return Box((s-term*x/7).lo,s.hi)


def mixed_score(L,Q,h,j):
    y = Box.root(Q/h)
    w = Box.value(Q)*tail(y)
    r = L+Q/(1-y)
    b = r if j == 1 else r*r-Q/((1-y)*(1-y))
    return negative_exp(w)*b/(L**j)


def finite_scores(L,Q):
    H = L*L/Q
    n = ceil(H)
    require(n > 2, 'short finite branch')
    if H == n:
        h, x, y = n, Box.value(0), Box.value(L/n)
    else:
        h = n-1
        d = Box.root((n*Q-L*L)/h)
        x = (L-h*d)/n
        y = (L+d)/n
        require(x.lo > 0 and x.hi < y.lo, 'finite endpoints')
    w = x*x*tail(x) + h*y*y*tail(y)
    e = negative_exp(w)
    u,v = x/(1-x), y/(1-y)
    return e*(u+h*v)/L, e*(2*h*u*v + h*(h-1)*v*v)/(L*L)


def derivative2(L,Q,h):
    """Box for S((y/(2-y))**2) - R2(y), same sign as the h derivative."""
    y = Box.root(Q/h)
    p = L*(1-y)+Q
    v = y/(2-y)
    z = v*v
    s = F(2,3)+F(4,5)*z
    w = Box(s.lo, (s+z*z/(1-z)).hi)
    return w - (2-y)*(2-y)*(2-y)*(p-1)/(2*(1-y)*(p*p-Q))


def family(power):
    D = 10**power
    return 3-F(isqrt(3*D**4), D**2)+F(1,D), F(1,D)


def target_family(m,alpha=F(1)):
    """Prescribe the multiplicity for sufficiently large m, using rational alpha."""
    alpha = F(alpha)
    require(m >= 2 and 0 < alpha < 3 and (3-alpha)**2 > 3, 'alpha range')
    y = alpha/m
    Q = m*y*y
    z = (y/(2-y))**2
    b = 2*(1-y)*(F(2,3)+F(4,5)*z)/(2-y)**3
    delta = 1-4*b*(1-b*Q)
    require(delta > 0, 'discriminant')
    root_lo = F(isqrt((delta.numerator*m**10)//delta.denominator),m**5)
    L_approx = ((1-root_lo)/(2*b)-Q)/(1-y)
    L = F((L_approx.numerator*m**3)//L_approx.denominator,m**3)
    return L,Q


def check(power,h):
    require(power >= 2 and isinstance(h,int), 'expected d>=2 and integer h')
    L,Q = family(power)
    return dict(check_instance(L,Q,h,8*power+32),d=power)


def check_instance(L,Q,h,scale_exponent):
    require(F(5,4) <= L <= F(13,10) and 0 < Q <= F(1,100),'parameter box')
    H = L*L/Q
    require(1 < h-1 < h+1 < H, 'interior neighbors')
    Box.scale = 10**scale_exponent
    # p=L(1-y)+Q in [9/8, 131/100], 0<y<=1/10.
    # S(z)<=361/360 < R1 forces the j=1 mixed maximum to be at h=1.
    require(F(361,360) < F(19,10)**3/(4*F(131,100)), 'j=1 decreasing')
    # R2 has negative logarithmic derivative. S grows strictly with y.
    require(-F(3,2) - F(5,4)/F(31,100) + F(10,9)
            + 2*F(13,10)*F(131,100)/(F(9,8)**2-F(1,100)) < 0, 'j=2 derivative')
    dleft, dright = derivative2(L,Q,h-1), derivative2(L,Q,h+1)
    require(dleft.lo>0 and dright.hi<0, 'derivative bracket')
    # Every other mixed j=2 score is bounded by one of these two neighbors.
    winner = mixed_score(L,Q,h,2)
    f1,f2 = finite_scores(L,Q)
    alternatives = {'mixed1_at_1':mixed_score(L,Q,1,1), 'finite1':f1, 'finite2':f2,
                    'left':mixed_score(L,Q,h-1,2), 'right':mixed_score(L,Q,h+1,2)}
    gaps = {k:[winner.lo-v.hi, winner.hi-v.lo] for k,v in alternatives.items()}
    require(all(x[0]>0 for x in gaps.values()), 'score separation')
    return {'h':h, 'j':2, 'scale_exponent':scale_exponent,
            'derivative_left_scaled_lower':dleft.lo,
            'derivative_right_scaled_upper':dright.hi,
            'winner_scaled':[winner.lo,winner.hi], 'central_score_gap_intervals_scaled':gaps}


def expected_winner(L,Q,h):
    """Reconstruct every displayed distribution and score field algebraically."""
    q = Q/h
    u,v = isqrt(q.numerator), isqrt(q.denominator)
    rational = u*u == q.numerator and v*v == q.denominator
    def form(a,b):
        if not b:
            return str(a)
        if rational:
            return str(a+b*F(u,v))
        return f'({a} + ({b})*sqrt({q}))'
    # C = 1 + 2Q/(L(1-y)) + (Q^2-Q)/(L^2(1-y)^2).
    # Use 1/(1-y)=(1+y)/(1-q) to avoid importing the main quadratic class.
    r = 2*Q/(L*(1-q))
    s = (Q**2-Q)/(L*(1-q))**2
    return {'t':0,'m':None,'h':h,'x':'0','y':form(0,1),'a':form(L,-h),
            'length':None,'j':2,
            'ratio':{'exp':form(0,h),'base':form(1,-1),'power':h,
                     'factor':form(1+r+s*(1+q),r+2*s)}}


def check_json(power,path,target=None):
    """Independently check the mathematical result, excluding optimizer trace data."""
    doc = json.loads(path.read_text(encoding='utf-8-sig'))
    if not isinstance(doc,dict):
        raise ValueError('expected a JSON object for the certificate')
    items = doc.get('F_interval')
    if not (isinstance(items,list) and len(items)==2 and all(isinstance(x,str) for x in items)):
        raise ValueError('F_interval must be an array of two decimal strings')
    winners = doc.get('winners')
    if not (isinstance(winners,list) and len(winners)==1 and isinstance(winners[0],dict)):
        raise ValueError('expected an array with one winning law')
    L,Q = family(power) if target is None else target_family(target)
    require(doc['mean']==str(L) and doc['variance']==str(L-Q) and doc['tau']==str(Q),
            'wrong moments')
    w, = winners
    require(type(w['h']) is int and w['h'] > 0,'wrong multiplicity')
    expected = expected_winner(L,Q,w['h'])
    require(json.dumps(w,sort_keys=True)==json.dumps(expected,sort_keys=True),
            'distribution or score mismatch')
    if target is None:
        proof = check(power,w['h'])
    else:
        require(w['h']==target, 'wrong target')
        proof = check_instance(L,Q,target,8*len(str(target))+32)
    S = 10**proof['scale_exponent']
    digits = doc['digits']
    require(type(digits) is int and digits>0, 'invalid digits')
    for item in items:
        parts = item.split('.')
        require(len(parts)==2 and all(t.isdecimal() for t in parts)
                and len(parts[1])==digits, 'malformed interval')
    lo,hi = map(F,items)
    require(0 < hi-lo <= F(2,10**digits), 'interval too wide')
    a,b = proof['winner_scaled']
    require(lo*S <= a and b <= hi*S,'F interval')
    for k in ('finite','strict_finite'):
        require(doc[k]=={'status':'supremum_only'},'finite status')
    require(doc['strict_closure']=='attained','strict closure status')
    return proof


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('d', type=int,nargs='?')
    p.add_argument('--target',type=int,help='prescribed h, using rational alpha=1')
    opt = p.add_mutually_exclusive_group()
    opt.add_argument('--h',type=int)
    opt.add_argument('--certificate',type=Path)
    args = p.parse_args()
    if (args.target is None)==(args.d is None):
        p.error('specify d or --target')
    if args.certificate:
        try:
            proof = check_json(args.d,args.certificate,args.target)
        except (ValueError, KeyError, OSError) as exc:
            p.error(str(exc))
    elif args.target is not None and args.h is None:
        proof = check_instance(*target_family(args.target),args.target,8*len(str(args.target))+32)
    elif args.d is not None and args.h is not None:
        proof = check(args.d,args.h)
    else:
        p.error('specify --target, d --h or a certificate')
    print(json.dumps(proof,indent=2))
