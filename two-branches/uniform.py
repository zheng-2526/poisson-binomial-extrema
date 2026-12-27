"""Certificate for the uniform transition displacement. Python standard library.

Run python -B uniform.py. All enclosures are rational, without floating point.
Indices 1..15 use two exact comparisons each. Two interval Taylor models
cover every integer h >= 16. See two.tex for why these checks suffice.
"""
from fractions import Fraction as Q
from math import factorial as fac, comb

def require(test, info):
    if not test:
        raise ArithmeticError(info)

B=10**48

class I:
    """Closed interval [l/B,r/B]. Every operation rounds out."""
    __slots__=('l','r')
    def __init__(self,l,r):
        self.l=l
        self.r=r
    def __neg__(self):
        return I(-self.r,-self.l)
    def __add__(self,z):
        if type(z)==int:
            return I(self.l+z*B,self.r+z*B)
        return I(self.l+z.l,self.r+z.r)
    __radd__=__add__
    def __sub__(self,z):
        return self+(-z)
    def __rsub__(self,z):
        return (-self)+z
    def __mul__(self,z):
        if type(z)==int:
            return I(z*self.l,z*self.r) if z>=0 else I(z*self.r,z*self.l)
        a,b,c,d=self.l,self.r,z.l,z.r
        w=(a*c,a*d,b*c,b*d)
        return I(min(w)//B,-(-max(w)//B))
    __rmul__=__mul__
    def __truediv__(self,z):
        if type(z)==int:
            require(z>0,'bad divisor')
            return I(self.l//z,-(-self.r//z))
        require(z.l>0,'nonpositive denominator')
        return I(self.l*B//(z.r if self.l>=0 else z.l),
                 -(-self.r*B//(z.l if self.r>=0 else z.r)))
    def inside(self,x,y):
        return x*B<self.l<=self.r<y*B
    def bound(self):
        return max(-self.l,self.r)
    def __repr__(self):
        return "[%d,%d]/B"%(self.l,self.r)

def interval(a,b=None):
    if b is None:
        b=a
    l=Q(a)*B
    r=Q(b)*B
    return I(l.numerator//l.denominator,-(-r.numerator//r.denominator))

zero=interval(0)
one=interval(1)
half=one/2

# T represents a_0 + ... + a_{N-1} s^{N-1} + a_N(s) s^N, on 0 <= s <= 1/H.
N,H,NP=12,16,36
J=4
R=interval(0,Q(1,H))
Unit=interval(0,1)

class T:
    __slots__=('a',)
    def __init__(self,*a):
        require(len(a)<=N+1,'degree')
        self.a=a+(zero,)*(N+1-len(a))
    def __getitem__(self,i):
        return self.a[i]
    def __neg__(self):
        return T(*(-x for x in self.a))
    def __add__(self,z):
        if type(z)!=T:
            return T(self[0]+z,*self.a[1:])
        return T(*(x+y for x,y in zip(self.a,z.a)))
    __radd__=__add__
    def __sub__(self,z):
        return self+(-z)
    def __rsub__(self,z):
        return (-self)+z
    def __mul__(self,z):
        if type(z)!=T:
            return T(*(x*z for x in self.a))
        a=[zero]*(2*N+1)
        for i,x in enumerate(self.a):
            if x.l or x.r:
                for j,y in enumerate(z.a):
                    a[i+j]=a[i+j]+x*y
        for i in range(2*N,N,-1):
            a[i-1]=a[i-1]+a[i]*R
        return T(*a[:N+1])
    __rmul__=__mul__
    def __truediv__(self,z):
        if type(z)!=T:
            return T(*(x/z for x in self.a))
        q=[]
        for i in range(N):
            a=self[i]
            for j in range(i):
                a=a-z[i-j]*q[j]
            q.append(a/z[0])
        return T(*q,(self-z*T(*q))[N]/z.eval())
    def eval(self,k=0):
        v=self[N]
        for i in range(N-1,k-1,-1):
            v=v*R+self[i]
        return v
    def check_norm(self):
        require(sum(x.bound()*H**(N-i) for i,x in enumerate(self.a))<=B*H**N,
                'series norm')
    def __repr__(self):
        return repr(self.a)

s=T(zero,one)
def ell(v):
    require(v[0].bound()==0,'ell at nonzero')
    a=T(one/((N+1)*(1-v.eval()*Unit)))
    for k in range(N,0,-1):
        a=v*a+one/k
    return a

def logratio(p):
    v=T(zero,*p.a[1:])/p[0]
    return v*ell(-v)

# Each omitted part of P and P_y has weighted norm at most 2/NP!.
Perr=T(*(interval(-Q(2*H**j,fac(NP)),Q(2*H**j,fac(NP))) for j in range(N+1)))
def lag(t,y):
    t.check_norm()
    y.check_norm()
    a,b=T(one),T()
    for k in range(NP,0,-1):
        u=(1-(k-1)*t)/(k*k)
        b=u*(a+y*b)
        a=1+u*y*a
    return a+Perr,b+Perr

Z0=7899784213435679581566396181450918710936
Z=interval(Q(Z0,10**40),Q(Z0+1,10**40))

def besseltest():
    # Lower and upper bounds of V=(1/2-x)I_0 + x I_0'.
    def V(x):
        a,v=Q(1),Q(0)
        for i in range(24):
            v+=a*(Q(1,2)+2*i-x)
            a*=x*x/(4*(i+1)**2)
        return v,v+2*a*(Q(1,2)+48-x)
    require(V(Q(Z.l,B))[0]>0>V(Q(Z.r,B))[1],'z bracket')
    print('z:',Z)

def branch(t,x,D):
    # The fixed point map has the form 1/2 + s times an analytic function.
    # Each iteration adds one exact Taylor coefficient of the stationary b.
    d=1-D
    b=T(half)
    for j in range(1,J+2):
        p=1-b*D
        y=x*x*b*(1-b)/d
        P,Py=lag(t,y)
        r=Py/P
        Alt=t*b*d/(2*p*r)+half
        if j<=J:
            b=T(*b.a[:j],Alt[j])
    S=(2*b-1)*p*r-b*t*d
    require(all(S[i].l<=0<=S[i].r for i in range(J+1)),('S',S))
    require(b.eval().l>=B//2 and b.eval().r<=7*B//10,'approximate b')
    F=-x*(ell(D)-b*(ell(b*D)-1))+logratio(P)
    return F,S.eval(J+1)

def gap_model(coeff):
    c=T(*coeff)
    require(c.eval().inside(Q(97,100),1),'offset range')
    x=T(Z)/(1+s*c)
    D=s*x
    f0,e0=branch(s,x,D)
    f1,e1=branch(s/(1+s),(1+s)*x,D)
    G=1-ell(-s)+f1-f0
    return G,e0,e1

def coefficients():
    coeff=[(6*Z+7)/12]
    for i in range(1,6):
        G,_,_=gap_model(coeff)
        require(all(G[j].l<=0<=G[j].r for j in range(i+2)),('G',i,G))
        coeff.append(-4*G[i+2])
    digits=[9783225440,196582856,380436793,-9718322,194837689,-54760576]
    for i,(a,m) in enumerate(zip(coeff,digits)):
        require(a.inside(Q(m,10**10),Q(m+1,10**10)),('coefficient',i,a))
        print('c%d:'%i,a)
    return coeff

def tail(coeff):
    for w,lo,hi in [(11,-584,-293),(14,166,390)]:
        G,e0,e1=gap_model(coeff+[interval(Q(w,1000))])
        require(all(G[j].l<=0<=G[j].r for j in range(8)),('vanishing',G))
        # For each branch the log loss at the approximate b is at most S(b)^2.
        err=(e0*e0+e1*e1).bound()
        v=G.eval(8)+I(-err,err)/(H**(2*(J+1)-8))
        require(v.inside(Q(lo,10**6),Q(hi,10**6)),('tail',w,v))
        print('h>=16, w=%d/1000, gap/s^8:'%w,v)

def scaled_lag(n,x):
    # Return L_n(x), L_n'(x) scaled by n! * denominator(x)^n.
    u,v=x.numerator,x.denominator
    b,a,r=1,1,0
    for i in range(n-1,-1,-1):
        b*=v
        r=r*u+a*v
        a=a*u+comb(n,i)*(fac(n)//fac(i))*b
    return a,r,fac(n)*b

def score_enclosure(n,d,steps=64):
    # Bounds for A and B with C_n = exp(A)*B.
    if n==1:
        return d,d,Q(1),Q(1)
    lo,hi=d,Q(1)
    for _ in range(steps):
        p=(lo+hi)/2
        a,r,_=scaled_lag(n,n*(1-p)*(p-d)/d)
        v=(p-1)*a+p*(1+d-2*p)*r/d
        if not v:
            lo=hi=p
            break
        if v>0:
            lo=p
        else:
            hi=p
    def factor(p,x):
        a,_,b=scaled_lag(n,x)
        return fac(n)*(d/(n*p))**n*Q(a,b)
    bl=factor(hi,n*(1-hi)*(lo-d)/d)
    bh=factor(lo,n*(1-lo)*(hi-d)/d)
    return n*lo,n*hi,bl,bh

def expneg(x,m):
    # Taylor polynomial of exp(-x), lower for m odd, upper for m even.
    v=Q(1)
    for j in range(m,0,-1):
        v=1-x*v/j
    return v

def finite(coeff):
    for h in range(1,H):
        x=interval(h)
        for i,a in enumerate(coeff):
            x=x+a/(h**i)
        left,right=(19,20) if h==1 else (11,14)
        if h==1:
            dl,du=Q(3,5),Q(5,8)
        elif h==2:
            dl,du=Q(5,8),1-Q(11,60)
        else:
            dl,du=1-Q(33,40*h),1-Q(11,20*(h+1))
        for w in (left,right):
            d_interval=1-Z/(x+interval(Q(w,1000*h**6)))
            # At the left offset take an upper d bound, at the right a lower one.
            d=Q(d_interval.r if w==left else d_interval.l,B)
            require(dl<d<du,('bracket',h,d))
            a,b,u,v=score_enclosure(h,d)
            c,e,y,z=score_enclosure(h+1,d)
            require(0<c-b<=e-a<3,('exponent',h,w))
            if w==left:
                require(z<u*expneg(e-a,47),('left comparison',h))
            else:
                require(y>v*expneg(c-b,48),('right comparison',h))
        print('h=%2d, w=(%d,%d)/1000: - +'%(h,left,right))

if __name__=='__main__':
    print('B =',B,'; N =',N,'; J =',J,'; NP =',NP)
    besseltest()
    a=coefficients()
    finite(a)
    tail(a)
    print('PASS')
