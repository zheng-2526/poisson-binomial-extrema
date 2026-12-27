"""Direct two-branch localization for exact rational and real algebraic input.

Call locate(Fraction(...)) or locate(Isolated(poly,lo,hi)). The latter
assumes that poly (dense descending integer coefficients) has exactly one
root in the rational bracket (lo,hi). The root must be simple, the endpoints
must not be roots, and 0 <= lo < hi <= 1. No root counting is performed. The result is the winning integer n. The corresponding
law and exact score are given implicitly in two.tex.

Run python -B locate.py for examples. Uses only formal.py and the standard
library. All sign decisions use rational enclosures. No index search.
"""
from fractions import Fraction as Q
from functools import lru_cache
from formal import coefficients

def check(test,details):
    if not test:
        raise ArithmeticError(details)

cut=Q(3,5)

class Isolated:
    def __init__(self,poly,lo,hi):
        self.poly=tuple(poly)
        self.a,self.b=Q(lo),Q(hi)
        check(all(type(x)==int for x in self.poly),'integer coefficients required')
        check(0<=self.a<self.b<=1 and self.sign(self.a)*self.sign(self.b)<0,
              'isolating bracket')
        self.left=self.sign(self.a)
    def sign(self,x):
        a,b=x.numerator,x.denominator
        r,z=0,1
        for c in self.poly:
            r=r*a+c*z
            z*=b
        return int(r>0)-int(r<0)
    def le(self,x):
        if x<=self.a:return False
        if x>=self.b:return True
        return self.sign(x)!=self.left
    def box(self,bits):
        a,b=self.a,self.b
        for _ in range(bits):
            x=(a+b)/2
            v=self.sign(x)
            if v==0:return x,x
            if v==self.left:a=x
            else:b=x
        return a,b

class Rational:
    def __init__(self,x):
        check(isinstance(x,Q) and 0<x<1,'use a Fraction in (0,1)')
        self.x=x
    def le(self,x):
        return self.x<=x
    def box(self,bits):
        return self.x,self.x

def bessel_sign(x,bits):
    # If zero is returned, the true zero z satisfies |x-z| <= 2^(-bits-1).
    W=1 << (bits+20+2*bits.bit_length())
    a,b=x.numerator,x.denominator
    l=u=W
    v=w=(b-2*a)*W
    for i in range(1,bits+13):
        den=(2*b*i)**2
        l=l*a*a//den
        u=-(-u*a*a//den)
        f=(4*i+1)*b-2*a
        if u<=2 or i==bits+12:
            w+=2*u*f
            break
        v+=l*f
        w+=u*f
    check(0<=w-v and (w-v)*(1<<(bits+4))<=2*b*W,'Bessel precision')
    return 1 if v>0 else (-1 if w<0 else 0)

@lru_cache(maxsize=8)
def zbox(bits):
    check(bits>=16,'precision')
    a,b=Q(25,32),Q(51,64)
    for _ in range(bits):
        x=(a+b)/2
        v=bessel_sign(x,bits)
        if not v:
            e=Q(1,1<<(bits+1))
            return x-e,x+e
        if v>0:a=x
        else:b=x
    return a,b

@lru_cache(maxsize=1)
def laurent():
    return coefficients()

@lru_cache(maxsize=8)
def constants(bits):
    z0,z1=zbox(bits)
    w0,w1=2*z0-1,2*z1-1
    ans=[]
    for poly in laurent():
        lo=hi=Q(0)
        for j,c in poly.p.items():
            a,b=c*w0**j,c*w1**j
            lo+=min(a,b)
            hi+=max(a,b)
        ans.append((lo,hi))
    return tuple(ans)

def cell_box(d,bits):
    dl,du=d.box(bits)
    if du==1:
        return None
    z0,z1=zbox(bits)
    return (z0*(1/(1-dl)-Q(1,2))-Q(7,12),
            z1*(1/(1-du)-Q(1,2))-Q(7,12))

def candidates(d):
    # Assumes d>3/5. Return one winner if certified, otherwise two candidates.
    bits=16
    while True:
        box=cell_box(d,bits)
        if box and box[1]-box[0]<=Q(1,2):
            a,b=box
            k=max(1,(a+b+1)//2)
            break
        bits*=2
    while True:
        a,b=cell_box(d,bits)
        c=constants(bits)
        lo=(a-k)*k**6
        hi=(b-k)*k**6
        for i in range(1,6):
            lo-=c[i][1]*k**(6-i)
            hi-=c[i][0]*k**(6-i)
        check(lo<=hi,'inverted offset')
        if hi-lo<=Q(1,5000):
            break
        bits*=2
    return screen(k,lo,hi)

def thresholds(k):
    # Theorem 1 for k=1 and the sharper theorem in Appendix A for k>=2.
    if k==1:
        return Q(19,1000),Q(20,1000)
    return Q(11974,10**6),Q(13026,10**6)

def screen(k,lo,hi):
    check(k>=1 and 0<=hi-lo<=Q(1,5000),'screening enclosure')
    lower,upper=thresholds(k)
    if hi<=lower:return (k,)
    if lo>=upper:return (k+1,)
    return k,k+1

def lag_short(n,y,L):
    # P and P_y to absolute error <2^-L, using fixed-point lower sums.
    check(0<=y<=2,'Laguerre argument')
    W=1<<(L+8+L.bit_length())
    u,v=y.numerator,y.denominator
    a=p=W
    r=0
    for j in range(1,min(n,L+4)+1):
        num=p*(n+1-j)
        r+=num//(n*j)
        p=num*u//(n*j*j*v)
        a+=p
        if not p:break
    return Q(a,W),Q(r,W)

def optimize(n,d,L):
    if n==1:return d,Q(1)
    check(cut<=d<1 and n*(1-d)<=2,'branch range')
    a,b=d,Q(1)
    for _ in range(L):
        p=(a+b)/2
        y=n*n*(1-p)*(p-d)/d
        P,Py=lag_short(n,y,L)
        g=1-1/p+n*(1+d-2*p)*Py/(d*P)
        if abs(g)<=Q(8,1<<L):
            return p,P
        if g>0:a=p
        else:b=p
    p=(a+b)/2
    P,_=lag_short(n,n*n*(1-p)*(p-d)/d,L)
    return p,P

def logq(x,L):
    # Fixed-point Horner evaluation of the atanh series.
    check(cut<=x<=8,'log domain')
    W=1<<(L+6)
    v=(x-1)/(x+1)
    a,b=v.numerator**2,v.denominator**2
    p=0
    for i in range(2*L+5,-1,-1):
        p=W//(2*i+1)+p*a//b
    return 2*v*Q(p,W)

def log_gap(d,k,bits):
    # Error strictly less than 2^(-bits).
    L=bits+(k+1).bit_length()+12
    a,b=d.box(L)
    x=max(cut,(a+b)/2)
    def f(n):
        p,P=optimize(n,x,L)
        return n*(p+logq(x/p,L))+logq(P,L)
    return f(k+1)-f(k)-k*logq(Q(k+1,k),L)

def compare(d,k):
    # Pay the index precision from the first round. Then L<=3*bits.
    bits=max(12,(k+1).bit_length())
    while True:
        v=log_gap(d,k,bits)
        if abs(v)>Q(1,1<<bits):
            return k+int(v>0)
        bits*=2

def locate(value,trace=False):
    d=value if isinstance(value,Isolated) else Rational(value)
    if d.le(cut):
        indices=(1,)
    else:
        indices=candidates(d)
    if trace:
        print('retained',indices,end=' ')
    if len(indices)==1:return indices[0]
    return compare(d,indices[0])

if __name__=='__main__':
    tests=[
        ('3/5',Q(3,5),1),
        ('5/8',Q(5,8),2),
        ('3/5, dense input',Isolated([0,5,-3],0,1),1),
        ('9/10, extra double root at 1',
         Isolated([10,-29,28,-9],Q(4,5),Q(19,20)),7),
        ('(sqrt(5)-1)/2',Isolated([1,1,-1],0,1),1),
        ('sqrt(2) over 2',Isolated([2,0,-1],0,1),2),
        ('near first tie, below',Q(618076558848248186647753,10**24),1),
        ('near first tie, above',Q(618076558848248186647754,10**24),2),
        ('3/4',Q(3,4),3),
        ('99/100',Q(99,100),79),
        ('1-10^-20',1-Q(1,10**20),78997842134356795815),
    ]
    for label,value,expected in tests:
        print(label,end=' ')
        n=locate(value,trace=True)
        print('winner',n)
        check(n==expected,(label,expected,n))
    print('PASS')
