"""Exact coefficient check in Q[w,w^-1], w = 2*z-1. Standard library only.

This check is independent of the Taylor remainder computation in uniform.py.
It also generates short Laurent forms for evaluating the coefficients.
"""
from fractions import Fraction as Q
from math import comb, factorial

def check(t,msg):
    if not t: raise ArithmeticError(msg)

class L:
    """Sparse Laurent polynomial with rational coefficients."""
    __slots__=('p',)
    def __init__(self,d):
        if isinstance(d,dict):
            self.p={i:c for i,c in d.items() if c}
        else:
            self.p={0:Q(d)} if d else {}
    def __neg__(self):
        return L({i:-c for i,c in self.p.items()})
    def __add__(self,x):
        if not isinstance(x,L):x=L(x)
        d=self.p.copy()
        for j,v in x.p.items():
            d[j]=d.get(j,0)+v
        return L(d)
    __radd__=__add__
    def __sub__(self,x):return self+(-x)
    def __rsub__(self,x):return (-self)+x
    def __mul__(self,x):
        if not isinstance(x,L):x=L(x)
        d={}
        for i,c in self.p.items():
            for j,v in x.p.items():
                d[i+j]=d.get(i+j,0)+c*v
        return L(d)
    __rmul__=__mul__
    def __truediv__(self,x):
        if not isinstance(x,L):x=L(x)
        check(len(x.p)==1,'non-monomial denominator')
        j,v=next(iter(x.p.items()))
        return L({i-j:c/v for i,c in self.p.items()})
    def __bool__(self):return bool(self.p)
    def __repr__(self):return str(self.p)

zero,one=L(0),L(1)
w=L({1:Q(1)})
z=(w+1)/2
Y=z*z/4
N=7

def normalized():
    # a[m,j] is the coefficient of t^m (i)_j in prod_{k=0}^{i-1} (1-k*t).
    M=[one,w/4]
    for j in range(1,2*N):
        M.append(Y*M[j-1]-j*M[j])
    a={0:Q(1)}
    table={}
    for m in range(N+1):
        for r in range(N+1-m):
            x=zero
            for j,c in a.items():
                for k in range(min(j,r)+1):
                    x+=M[j+r-k]*(c*comb(j,k)*comb(r,k)*factorial(k))
            table[m,r]=x/factorial(r)
        nxt={}
        for j,c in a.items():
            nxt[j+1]=nxt.get(j+1,0)-j*c/(j+1)
            nxt[j+2]=nxt.get(j+2,0)-c/(j+2)
        a=nxt
    return table

class T:
    """Power series through s^d with coefficients in the Laurent ring."""
    __slots__=('a','d')
    def __init__(self,d,*a):
        self.a=tuple(x if isinstance(x,L) else L(x) for x in a)+(zero,)*(d+1-len(a))
        self.d=d
    def __getitem__(self,i):return self.a[i]
    def __neg__(self):return T(self.d,*(-x for x in self.a))
    def __add__(self,z):
        if not isinstance(z,T):
            return T(self.d,self[0]+z,*self.a[1:])
        check(z.d==self.d,'ring mismatch')
        return T(self.d,*(x+y for x,y in zip(self.a,z.a)))
    __radd__=__add__
    def __sub__(self,z):return self+(-z)
    def __rsub__(self,z):return (-self)+z
    def __mul__(self,z):
        if not isinstance(z,T):
            return T(self.d,*(x*z for x in self.a))
        check(z.d==self.d,'ring mismatch')
        a=[zero]*(self.d+1)
        for i,x in enumerate(self.a):
            if x:
                for j,y in enumerate(z.a[:self.d-i+1]):
                    if y:a[i+j]+=x*y
        return T(self.d,*a)
    __rmul__=__mul__
    def __truediv__(self,z):
        if not isinstance(z,T):
            return T(self.d,*(x/z for x in self.a))
        check(z.d==self.d,'ring mismatch')
        q=[]
        for i in range(self.d+1):
            a=self[i]
            for j in range(i):
                a-=z[i-j]*q[j]
            q.append(a/z[0])
        return T(self.d,*q)
    def cut(self,j):return T(j,*self.a[:j+1])

def ell(v):
    check(not v[0],'ell base point')
    a=T(v.d)
    for j in range(v.d+1,0,-1):
        a=v*a+Q(1,j)
    return a

def P(t,u,table,du=False):
    check(not t[0] and not u[0],'P base point')
    a=T(t.d)
    for m in range(t.d,-1,-1):
        b=T(t.d)
        for r in range(t.d-m,-1,-1):
            x=(r+1)*table[m,r+1] if du else table[m,r]
            b=u*b+x
        a=t*a+b
    return a

def branch(t,R,D,table):
    # R=x/z, u=y/Y-1. Truncating b through degree 3 suffices through s^7.
    d=1-D
    bc=[L(Q(1,2))]
    for j in range(1,4):
        a=j-1
        b=T(a,*bc)
        u=4*R.cut(a)*R.cut(a)*b*(1-b)/d.cut(a)-1
        p=1-b*D.cut(a)
        num=b*d.cut(a)*P(t.cut(a),u,table)*Y
        den=2*p*P(t.cut(a),u,table,True)
        bnext=t.cut(j)*T(j,*(num/den).a)
        bc.append(bnext[j])
    b=T(t.d,*bc)
    u=4*R*R*b*(1-b)/d-1
    v=P(t,u,table)-1
    return -R*z*(ell(D)-b*(ell(b*D)-1))+v*ell(-v)

def gap(c,table):
    s=T(c.d,0,1)
    R=T(c.d,1)/(1+s*c)
    D=s*R*z
    return 1-ell(-s)+branch(s/(1+s),(1+s)*R,D,table)-branch(s,R,D,table)

def coefficients():
    table=normalized()
    coeff=[]
    for i in range(6):
        d=max(3,i+2)
        g=gap(T(d,*coeff),table)
        check(all(not g[j] for j in range(i+2)),('cancellation',i))
        coeff.append(-4*g[i+2])
    check(not (coeff[0]-(6*z+7)/12),'leading shift')
    a=(z-1)*(120*z*z*z-176*z*z+59*z-5)/(288*w*w)
    check(not (coeff[1]-a),'first correction')
    # Sum of derivative magnitudes of the separate Laurent terms on the
    # initial Bessel bracket. Used for the explicit width bound in Section 6.
    sensitivity=sum(2*abs(j*c)*max(Q(9,16)**(j-1),Q(19,32)**(j-1))
                    for a in coeff[1:] for j,c in a.p.items() if j)
    check(sensitivity<3,'Laurent sensitivity')
    return coeff

if __name__=='__main__':
    from math import lcm
    for j,a in enumerate(coefficients()):
        d=lcm(*(x.denominator for x in a.p.values()))
        m=min(a.p)
        u=tuple(int(d*a.p.get(k,0)) for k in range(m,max(a.p)+1))
        print(j,m,d,u)
    print('PASS')
