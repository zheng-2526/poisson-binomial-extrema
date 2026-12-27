"""Exact positivity certificates for the finite first-descent theorem.

Python 3.10+ with the standard library. Run python -I -B -S verify.py.
All signs use integers and rational numbers. No file inputs or network access.
"""
from fractions import Fraction as F
from math import comb, lcm
from itertools import product

if not __debug__:
    raise RuntimeError("Assertions must be enabled")

class Poly:
    def __init__(self,val=0):
        if isinstance(val,dict):
            self.c = {k:v for k,v in val.items() if v}
        elif type(val) is Poly:self.c=val.c
        else:self.c={(0,0,0):F(val)} if val else {}
    def __add__(self,y):
        d=self.c.copy()
        for k,v in Poly(y).c.items():d[k]=d.get(k,0)+v
        return Poly(d)
    __radd__=__add__
    def __neg__(self):return Poly({k:-v for k,v in self.c.items()})
    def __sub__(self,y):return self+(-Poly(y))
    def __rsub__(self,y):return -self+y
    def __mul__(self,y):
        d={}
        for (i,j,h),v in self.c.items():
            for (a,b,c),u in Poly(y).c.items():
                k=i+a,j+b,h+c
                d[k]=d.get(k,0)+v*u
        return Poly(d)
    __rmul__=__mul__
    def __pow__(self,a):
        assert isinstance(a,int) and a>=0
        if a<2:return self if a else Poly(1)
        tmp=self**(a//2)
        return tmp*tmp*(self if a%2 else Poly(1))
    def __truediv__(self,y):return self*(1/F(y))
    def positive(self,name,*intervals):
        assert self.c
        # Substitute (a+b*u)/(1+u) for each compact coordinate,
        # clear positive denominators. None means [0,infinity).
        data=self.c.copy()
        vertices=[[0] for _ in range(3)]
        for j,box in enumerate(intervals):
            if box is None:continue
            a,b=map(F,box)
            n=max(k[j] for k in data)
            vertices[j]=[0,n]
            coeff=[]
            for i in range(n+1):
                v=[0]*(n+1)
                for r in range(i+1):
                    for s in range(n-i+1):
                        v[r+s]+=comb(i,r)*a**(i-r)*b**r*comb(n-i,s)
                coeff.append(v)
            d={}
            for k,y in data.items():
                for i,r in enumerate(coeff[k[j]]):
                    l=k[:j]+(i,)+k[j+1:]
                    d[l]=d.get(l,0)+r*y
            data=d
        assert all(v>=0 for v in data.values()),name
        assert all(data.get(key,0)>0 for key in product(*vertices)),name

X,Y,Z=[Poly({tuple(int(i==j) for i in range(3)):F(1)}) for j in range(3)]

def large_c():
    # Certificate A. In 02-high.md the harmonic bound is h/k and v-hat is v/k^2.
    m=X+6
    h=(m+4)*(m-1)-2*(m-5)
    k=m*(m+4)*(m-1)
    W=F(1717,1000)*(k-2*h)*k-F(26,25)*k*k+(m+2)*h*h
    W.positive('W')
    v=h*k+F(13,200)*W
    (F(19,100)*k*k-v).positive('s < 0.19')
    d=Y
    T=1-d*d
    def margin(v,h):
        return (3*(m+2)*(T*h*h+v*((1+d)*h-v))-(m+4)*T*((T+2+d)*h-2*v)*h)
    margin(F(17,100),1).positive('v < 0.17',None,(0,F(283,1000)))
    for x in ((0,3),(3,5),(5,7),(7,12),(12,30)):
        for y in ((0,F(1,5)),(F(1,5),F(1,4)),(F(1,4),F(283,1000))):
            margin(v,k*k).positive('v < s',x,y)
    tmp=margin(v,k*k)
    tmp=sum(z*(X+30)**i*Y**j for (i,j,_),z in tmp.c.items())
    tmp.positive('v < s',None,(0,F(283,1000)))
    q=F(23,48);p=F(147,200);u=p*(1-p)
    assert q/(F(76,25)-u)/(q+(1-q)*p)**2>F(226,1000)
    assert F(226,1000)*(1-p)*(1+2*F(226,1000)*u)>F(13,200)
    print("A   Delta > 0, 0 < v-hat < 19/100, both kernel inequalities certified")
    # Certificate B. q=a/A, k0=b/B, z0=c/C, b0=e/D.
    T,d,v=X,Y,Z
    A=T+1+d-v;B=T+2+d-2*v;C=T-2*v+3+d;D=C+1
    a,b,c,e=T,T-v,T-2*v,T-2*v
    L=F(24,25)
    G=L*(a*B*C*D-2*b*A*C*D+c*A*B*D)-(a*b*C*D-2*b*c*A*D+c*e*A*B)
    G.positive('24A1 > 25A2',(F(92,100),F(109,100)),(F(-283,1000),F(283,1000)),(0,F(17,100)))
    q,y=X,Y
    k=F(51,76)*q
    G=(1+y)**3*(2*(1-q)-(1+3*y)*q*(1-k)+(2*y+4*y**2)*q*k)
    (F(19,10)-G).positive('slope X bound',(F(23,48),F(2,3)),(0,F(53,147)))
    print('B   24 A1 > 25 A2 and derivative upper bound certified')

def split_lines(shape,axis):
    a,b,c=shape
    delta=[b*c,c,1][axis]
    for idx in range(0,a*b*c,delta*shape[axis]):
        for off in range(idx,idx+delta):yield off,delta

def tensor(p,box):
    """Tensor of Bernstein coefficients, multiplied by common positive integers.

    Transform each axis by x=(lo+hi*u)/(1+u), clear denominators, then
    divide the coefficient of u^j by binom(degree,j), up to common scale.
    """
    shape=[1+max(k[j] for k in p.c) for j in range(3)]
    d=lcm(*(v.denominator for v in p.c.values()))
    a,b,c=shape
    data=[0]*(a*b*c)
    for (i,j,k),v in p.c.items():data[(i*b+j)*c+k]=int(v*d)
    for axis,(lo,hi) in enumerate(box):
        lower,upper=F(lo),F(hi)
        den=lcm(lower.denominator,upper.denominator)
        L,H=int(den*lower),int(den*upper)
        n=shape[axis]-1
        mat=[[0]*(n+1) for j in range(n+1)]
        for i in range(n+1):
            for r in range(i+1):
                v=comb(i,r)*L**(i-r)*H**r*den**(n-i)
                for s in range(n-i+1):
                    mat[r+s][i]+=v*comb(n-i,s)
        scale=lcm(*(comb(n,i) for i in range(n+1)))
        mat=[[v*(scale//comb(n,i)) for v in row] for i,row in enumerate(mat)]
        for base,delta in split_lines(shape,axis):
            sl=slice(base,base+(n+1)*delta,delta);vals=data[sl]
            data[sl]=[sum(x*y for x,y in zip(vals,row)) for row in mat]
    return shape,data

def halve(t,axis):
    """de Casteljau at 1/2. Child vectors scaled by 2^n."""
    shape,data=t
    n=shape[axis]-1
    a,b=[0]*len(data),[0]*len(data)
    for base,delta in split_lines(shape,axis):
        vals=data[base:base+(n+1)*delta:delta]
        for i in range(n+1):
            a[base+i*delta]=vals[0]<<(n-i)
            b[base+(n-i)*delta]=vals[-1]<<(n-i)
            vals=[x+y for x,y in zip(vals,vals[1:])]
    return (shape,a),(shape,b)

def prove_any(name,ps,box,order=(0,1,2),maxdepth=30):
    counts=[0]*len(ps)
    nodes=[0,0]
    def rec(cs,depth,box):
        nodes[0]+=1;nodes[1]=max(nodes[1],depth)
        if depth>=maxdepth:
            raise ValueError((name,depth,box,nodes))
        keep=[]
        for i,t in cs:
            if min(t[1])>0:
                counts[i]+=1
                return
            if max(t[1])>0:keep.append((i,t))
        if not keep:raise ValueError((name,depth,box,nodes))
        j=order[depth%len(order)]
        a,b=box[j];m=(a+b)/2
        parts=[(i,halve(t,j)) for i,t in keep]
        for h in range(2):
            subbox=box.copy()
            subbox[j]=[(a,m),(m,b)][h]
            rec([(i,pair[h]) for i,pair in parts],depth+1,subbox)
    rec([(i,tensor(p,box)) for i,p in enumerate(ps)],0,[tuple(map(F,q)) for q in box])
    print(name,'leaves',sum(counts),'depth',nodes[1],'counts',counts)

def polynomials(a,z,u,v,order_cap=False):
    """T=v/u. Lower bound V=VN/VD, upper bound G=GN/GD.
    With order_cap=True, u=1/T and v=1. Return margins, positive if
    a necessary condition fails, in the order listed in 04-verification.
    """
    t=a+(1-a)*z*z
    A=(1-t)/2
    B=(1+2*a)/3
    C=1-B
    L= u+A*v
    J=(1+t)*(u+v/2)
    H=u*u+2*u*v+A*v*v
    VN=(u+v)*L*(H*H+u*v*J*J)
    VD=J*J*H*H
    w=(1-z)*(1+2*z)
    P=3*(1+z)*u+(1-2*a)*w*v
    Q=4*(1+z)*u+(1-3*a)*w*v
    GN=3*(1-2*a)*(1+2*z)*L*Q
    GD=2*(1-a)*(1+z)*P*P
    def check(n,d):
        return C*d-n, VN*(d-n)-B*VD*d
    simple=list(check(GN,GD))
    if order_cap:
        assert u is Z and (v-1).c=={}
        # y = u, v=1
        b=1-3*t+2*t*u
        A2=6*A
        P=A2*u+b
        Q=4*(1-2*a)*A2*u+3*(1-3*a)*b
        ON=b*L*Q
        OD=4*(1-2*a)*A*P*P
        simple.extend([t-u,-b,*check(ON,OD)])
    return simple, (VN,VD,GN,GD)

def far():
    a,z=X,Y
    uv=(0,1)
    p,h=polynomials(a,z,Z,Poly(1),order_cap=True)
    prove_any('T>=1',p,[(0,F(1,5)),uv,uv],order=(1,2,0))
    p,h=polynomials(a,z,Poly(1),Z)
    prove_any('high z',p,[(0,F(1,5)),(F(3,25),1),uv])
    prove_any('high T',p,[(0,F(1,5)),(0,F(3,25)),(F(1,2),1)])
    prove_any('small m',p,[(F(1,8),F(1,5)),(0,F(3,25)),(0,F(1,2))])


def derivative(p,j):
    d={}
    for k,y in p.c.items():
        if k[j]:
            key=k[:j]+(k[j]-1,)+k[j+1:]
            d[key]=k[j]*y
    return Poly(d)

def cancel(p,j,m):
    assert all(k[j]>=m for k in p.c)
    return Poly({k[:j]+(k[j]-m,)+k[j+1:]:v for k,v in p.c.items()})

def near():
    a,z=X,Y
    box=[(0,F(1,9)),(0,F(3,25)),(0,F(1,2))]
    p,h=polynomials(a,z,Poly(1),Z)
    p0,h0=polynomials(a,Poly(0),Poly(1),Z)
    v,d,g,e=h
    V,D,G,E=h0
    gv=G*e-g*E
    vv=V*d-v*D
    prove_any('G(0,T)>G(z,T)',[cancel(gv,1,2)],box)
    prove_any('H(0,T)>H(z,T)',[cancel(20*gv*D*d-3*vv*E*e,1,2)],box)
    def deriv(n,d):
        return derivative(n,2)*d-derivative(d,2)*n
    prove_any('G(0,T) strictly increasing',[deriv(G,E)],box)
    prove_any('H(0,T) strictly decreasing',[3*deriv(V,D)*E*E-20*deriv(G,E)*D*D],box)
    low=a*(F(4,3)+F(5,2)*a+7*a*a)
    p,h=polynomials(a,Poly(0),Poly(1),low)
    v,d,g,e=h
    prove_any('V(0,low)<1',[cancel(d-v,0,2)],box)
    prove_any('G(0,low)>C',[cancel(-p[0],0,1)],box)
    p,h=polynomials(a,Poly(0),Poly(1),Poly(F(1,2)))
    v,d,g,e=h
    prove_any('V(0,1/2)>1',[v-d],box)

def candidate():
    # Certificate E. Remove (1-a*T) exactly, then check T in [0,infinity).
    a,T=X,Y
    _,h=polynomials(a,Poly(0),Poly(1),T)
    v,d,_,_=h
    M=derivative(v,1)*d-v*derivative(d,1)
    q=[
        12+12*a+8*a**2,
        46+14*a+16*a**2,
        84-26*a+14*a**2+4*a**3,
        86-72*a+10*a**2+8*a**3,
        48-66*a+12*a**2+6*a**3,
        (27-51*a+21*a**2+3*a**3)/2,
        (3-7*a+5*a**2-a**3)/2,
    ]
    H=1+2*T+(1-a)*T*T/2
    Q=sum(p*T**i for i,p in enumerate(q))
    assert not (M*(1+a)**2*(2+T)**3*H**3-d*d*(1-a*T)*Q).c
    for p in q:
        p.positive("coefficient in the derivative",(0,F(1,4)))
    print("E   candidate variance strictly increasing on 0 <= T < 1/a")
    print("n   floor(10^8 T0)  floor(10^8 K*)   sign(K*-B_n)")
    for m in (4,5,6,7,8,9,10,11,19,99):
        a=F(1,m)
        A=(1-a)/2
        r=2*(1-2*a)/3/(1-a)
        nu=3*(1-3*a)/4/(1-2*a)
        def variance(t):
            S=(1+t)/(1+A*t)
            return S/(1+a*S)**2+S*t/(S+t)**2
        lo=F(0)
        hi=F(1,1 if m==4 else 2)
        assert variance(lo)<1<variance(hi)
        for _ in range(52):
            t=(lo+hi)/2
            if variance(t)<1:lo=t
            else:hi=t
        # Evaluate each positive factor on [lo,hi]. No monotonicity
        # assumption on the quotient in this independent table.
        g_lo=r*(1+A*lo)*(1+nu*r*A*lo)/(1+r*A*hi)**2
        g_hi=r*(1+A*hi)*(1+nu*r*A*hi)/(1+r*A*lo)**2
        k_lo,k_hi=1-g_hi,1-g_lo
        B=(1+2*a)/3
        assert k_lo>B if m<=8 else k_hi<B
        def floor8(u,v):
            assert u<=v and int(10**8*u)==int(10**8*v)
            return int(10**8*u)
        print(m+1,floor8(lo,hi),floor8(k_lo,k_hi),"+" if m<=8 else "-")

if __name__=="__main__":
    large_c()
    print("C   global exclusion boxes")
    far()
    print("D   comparison near the equal lower group")
    near()
    candidate()
    print("All exact sign checks passed.")
