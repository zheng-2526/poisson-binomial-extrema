"""Exact certificate for the shape of the sixth-order transition remainder.

Run python -B verify_shape.py. No file input, network or nonstandard modules.
The six Laurent forms are candidate data and are proved inside this file.
The only approximate arithmetic proposes a bracket for z. Both endpoints are
certified by exact integers. See the proof for cancellation and tail bounds.
"""
from decimal import Decimal, localcontext
from fractions import Fraction as Q
from functools import lru_cache
from math import comb, factorial

# 1. Exact integers, dyadic balls and formal power series.

def require(ok, note):
    if not ok:
        raise ArithmeticError(note)

def ceildiv(x, y):
    return -((-x) // y)

def showint(x, places):
    z = str(abs(x)).zfill(places + 1)
    return ("-" if x < 0 else "") + (z[:-places] + "." + z[-places:] if places else z)

def showrange(lo, hi, places=12):
    k = 10**places
    return "[" + showint(int((lo*k)//1), places) + ", " + showint(int(-((-hi*k)//1)), places) + "]"

# Rows (lowest exponent, common denominator, ascending numerator coefficients).
# Only candidate mathematical data. The identity proof verifies all six rows.
ROWS=(
    (0, 12, (10, 3)),
    (-2, 1152, (9, 18, -29, -28, 30)),
    (-3, 207360, (540, 945, 270, 2903, -20, -3110)),
    (-5, 39813120, (4860, 66015, 90990, -82890, -286200, -591697, 78706, 329932, 68244, -9288)),
    (-6, 3344302080, (340200, 2661120, 1594215, -6552882, -4705722, 13069728, 38175119, -8096942, -16140572, -8130024, 1340640)),
    (-8, 4815794995200, (16074450, 495246150, 2437547175, 961717050, -5693017365, -5298195420, -2144909025, -12977781390, -37642210421, 11104292706, 19952071170, 10708444800, -1133064800, -283329240, 17982000)),
)
@lru_cache(None)
def data():
    rows=[]
    for i,(offset,den,nums) in enumerate(ROWS):
        row=tuple((offset+t,Q(a,den)) for t,a in enumerate(nums) if a)
        require(all(abs(p)<=2*i+1 for p,c in row),"Laurent support")
        rows.append(row)
    require(len(rows)==6,"number of rows")
    return tuple(rows)

def laurent(w):
    return [sum((w**p) * c for p,c in row) for row in data()]

# The decimal Newton step merely proposes rational endpoints.
# All proof tests use exact integers, fractions or certified dyadic balls.
def bessel_enclose(x, last=110):
    a,b = x.numerator, x.denominator
    # Evaluate weighted V by backward recurrence in a common denominator.
    # Truncate before j=last. The omitted weighted terms are positive
    # with successive ratios less than 1/2 for x in [3/4,4/5].
    require(Q(3,4) <= x <= Q(4,5), "V domain")
    lo,hi,den = 0, 2*((4*last+1)*b-2*a), 1
    for i in range(last,0,-1):
        den *= (2*b*i)**2
        common = ((4*i-3)*b-2*a)*den
        lo,hi = common + a*a*lo, common + a*a*hi
    return lo,hi,2*b*den

@lru_cache(None)
def zbracket():
    with localcontext() as ctx:
        ctx.prec = 250
        x = Decimal("0.79")
        for step in range(8):
            t = f = Decimal(1)
            g = Decimal(0)
            for j in range(1,125):
                t = t*x*x/(4*j*j)
                f += t
                g += 2*j*t/x
            x -= ((Decimal("0.5")-x)*f+x*g)/((x-1)*f+(Decimal("0.5")-x)*g)
        D = 10**220
        a = int(x*D)
    lo,hi = Q(a,D), Q(a+1,D)
    require(bessel_enclose(lo)[0] > 0 and bessel_enclose(hi)[1] < 0, "V signs")
    return lo,hi

# Fixed-point midpoint-radius balls [m-e,m+e]/W. No binary float.
W = 1 << 832

class Ball:
    __slots__ = ("m","e")
    def __init__(self, x=0):
        if type(x) == int:
            self.m, self.e = x*W, 0
        elif type(x) == Q:
            self.m, r = divmod(x.numerator*W, x.denominator)
            self.e = int(r != 0)
        elif type(x) == Ball:
            self.m,self.e = x.m,x.e
        else:
            raise TypeError(type(x))
    @classmethod
    def make(cls, m, e):
        a = cls.__new__(cls)
        a.m, a.e = m, e
        return a
    @classmethod
    def box(cls, lo, hi):
        require(lo <= hi, "ordered interval")
        l, r = int((lo*W)//1), int(-((-hi*W)//1))
        return cls.make((l+r)//2, (r-l+1)//2)
    @property
    def lo(self): return Q(self.m-self.e,W)
    @property
    def hi(self): return Q(self.m+self.e,W)
    def mag(self): return Q(abs(self.m)+self.e,W)
    def widen(self,x):
        require(x>=0,"nonnegative width")
        return Ball.make(self.m, self.e+int(-((-x*W)//1)))
    def __neg__(self):
        return Ball.make(-self.m,self.e)
    def __add__(self, b):
        if isinstance(b,Jet): return NotImplemented
        if type(b) != Ball: b=Ball(b)
        return Ball.make(self.m+b.m,self.e+b.e)
    __radd__ = __add__
    def __sub__(self,b): return self+(-b)
    def __rsub__(self,b): return b+(-self)
    def __mul__(self,b):
        if isinstance(b,Jet): return NotImplemented
        if type(b) == int: return Ball.make(self.m*b,self.e*abs(b))
        if type(b) != Ball: b=Ball(b)
        center, rem = divmod(self.m*b.m,W)
        err = abs(self.m)*b.e + abs(b.m)*self.e + self.e*b.e + rem
        return Ball.make(center,ceildiv(err,W))
    __rmul__ = __mul__
    def __truediv__(self,b):
        if isinstance(b,Jet): return NotImplemented
        if type(b)!=Ball: b=Ball(b)
        require(abs(b.m)>b.e, "division through zero")
        center, rem = divmod(self.m*W,b.m)
        err = self.e*W + abs(center)*b.e + abs(rem)
        return Ball.make(center,ceildiv(err,abs(b.m)-b.e))
    def __rtruediv__(self,b): return Ball(b)/self
    def __pow__(self,n):
        if n<0: return 1/(self**(-n))
        y=Ball(1)
        for j in range(n): y=y*self
        return y
    def __bool__(self): return bool(self.m or self.e)
    def __repr__(self): return showrange(self.lo,self.hi,16)

class Jet:
    """A finite formal series. Degree truncation only, no remainder folding."""
    __slots__=("n","a")
    def __init__(self,n,*a):
        require(len(a)<=n+1,"truncated jet")
        self.n=n
        self.a=tuple(Q(x) if type(x)==int else x for x in a)+(Q(0),)*(n+1-len(a))
    def __getitem__(self,j): return self.a[j]
    def __neg__(self): return Jet(self.n,*(-x for x in self.a))
    def __add__(self,b):
        if not isinstance(b,Jet): return Jet(self.n,self[0]+b,*self.a[1:])
        require(self.n==b.n,"jet degree sum")
        return Jet(self.n,*(x+y for x,y in zip(self.a,b.a)))
    __radd__=__add__
    def __sub__(self,b): return self+(-b)
    def __rsub__(self,b): return b+(-self)
    def __mul__(self,b):
        if not isinstance(b,Jet): return Jet(self.n,*(x*b for x in self.a))
        require(self.n==b.n,"jet degree product")
        s=[Q(0)]*(self.n+1)
        for i,x in enumerate(self.a):
            if x:
                for j,y in enumerate(b.a[:self.n+1-i]):
                    if y: s[i+j]+=x*y
        return Jet(self.n,*s)
    __rmul__=__mul__
    def __truediv__(self,b):
        if not isinstance(b,Jet): return Jet(self.n,*(x/b for x in self.a))
        require(self.n==b.n,"jet degree quotient")
        out=[]
        for j,x in enumerate(self.a):
            out.append((x-sum(y*b[j-k] for k,y in enumerate(out)))/b[0])
        return Jet(self.n,*out)
    def __rtruediv__(self,b): return Jet(self.n,b)/self
    def cut(self,n): return Jet(n,*self.a[:n+1])
    def diff(self): return Jet(self.n,*(k*x for k,x in enumerate(self.a) if k))
    def logrel(self):
        q=self.diff()/self
        return Jet(self.n,0,*(q[i]/(i+1) for i in range(self.n)))
    def at(self,x,low=0):
        out=self[-1]
        for i in range(self.n-1,low-1,-1): out=out*x+self[i]
        return out

def ell(v):
    require(not v[0],"ell constant")
    # l(v) = -log(1-v)/v. The explicit sum avoids division by v.
    a=Jet(v.n,1)
    term=a
    for i in range(1,v.n+1):
        term=term*v
        a=a+term/(i+1)
    return a

def check_constants():
    zl,zu=zbracket()
    z=Ball.box(zl,zu)
    require(Q(789,1000)<z.lo<=z.hi<Q(79,100),"Bessel root range")
    aa=laurent(2*z-1)
    digits=[9783225440,196582856,380436793,-9718322,194837689,-54760576]
    for m,v in zip(digits,aa):
        require(Q(m,10**10)<v.lo<=v.hi<Q(m+1,10**10), "coefficient table")
    return z,aa

# 2. Laurent identities from ordinary power moments.

def value(i,m,r):
    poly=[1]+[0]*m
    for j in range(i):
        for k in range(m,0,-1):
            poly[k]-=j*poly[k-1]
    return poly[m]*comb(i,r)

def interpolate(m,r):
    # Ordinary power coefficients of binom(i,r) [t^m] prod(1-j*t).
    deg=2*m+r
    vals=[value(i,m,r) for i in range(deg+1)]
    out=[Q(0)]*(deg+1)
    basis=[Q(1)]
    for k in range(deg+1):
        for j,a in enumerate(basis): out[j]+=vals[0]*a
        vals=[b-a for a,b in zip(vals,vals[1:])]
        basis=[(a-k*b)/(k+1) for a,b in zip([Q(0)]+basis,basis+[Q(0)])]
    for i in range(deg+1,deg+4):
        require(sum(c*i**j for j,c in enumerate(out))==value(i,m,r), "interpolation")
    return out

BASIS={(m,r):interpolate(m,r) for m in range(8) for r in range(8-m)}

def tables(w):
    # With theta=Y*d/dY, theta H=J, theta J=Y H, use theta^i H=A H+B J.
    z=(w+1)/2
    Y=z*z/4
    A=[Q(1)]+[Q(0)]*14
    B=[Q(0)]*15
    powers=[Y**j for j in range(15)]
    moments=[]
    for i in range(15):
        moments.append(sum(v*(a+b*w/4) for v,a,b in zip(powers,A,B)))
        A,B=([j*a+(B[j-1] if j else 0) for j,a in enumerate(A)],
             [a+j*b for j,(a,b) in enumerate(zip(A,B))])
    return {mr:sum(v*c for v,c in zip(moments,row)) for mr,row in BASIS.items()}

def normalized(table,t,u,deriv=False):
    n=t.n
    ts=[Jet(n,1)]
    us=[Jet(n,1)]
    for j in range(n):
        ts.append(ts[-1]*t)
        us.append(us[-1]*u)
    return sum(ts[m]*us[r]*((r+1)*table[m,r+1] if deriv else table[m,r])
               for m in range(n+1) for r in range(n-m+1))

def formal_branch(t,R,D,w,table):
    # Solve E=(2b-1)p P_u - b t d Y P=0 by its linearized coefficients.
    # The derivative in b at s=0 is w/2.
    y0=(w+1)**2/16
    b=[Q(1,2)]
    d=1-D
    for j in range(1,4):
        a=Jet(j,*b)
        u=4*a*(1-a)*R.cut(j)*R.cut(j)/d.cut(j)-1
        h=t.cut(j)
        p=1-a*D.cut(j)
        residual=(2*a-1)*p*normalized(table,h,u,True)-a*h*d.cut(j)*y0*normalized(table,h,u)
        require(all(x==0 for x in residual.a[:j]),"residual identity")
        b.append(-2*residual[j]/w)
    a=Jet(t.n,*b)
    u=4*a*(1-a)*R*R/d-1
    P=normalized(table,t,u)
    require(P[0]==1,"normalization")
    return P.logrel()-R*(w+1)/2*(ell(D)-a*(ell(a*D)-1))

def check(w):
    coeff=laurent(w)
    z=(w+1)/2
    require(coeff[0]==(6*z+7)/12,"a0")
    require(coeff[1]==(z-1)*(120*z**3-176*z*z+59*z-5)/(288*w*w),"a1")
    s=Jet(7,0,1)
    R=1/(1+s*Jet(7,*coeff))
    D=z*s*R
    T=tables(w)
    G=1-ell(-s)+formal_branch(s/(1+s),R*(1+s),D,w,T)-formal_branch(s,R,D,w,T)
    require(all(c==0 for c in G.a),("identity",w,G.a))

# 3. Cauchy estimates on |s|<=1/4, with a degree-six stationary polynomial.

J=6
N=30
K=45
z,a=check_constants()

def geom(n,i,bb,q):
    s=Jet(n,0,1)
    c=Jet(n,*(a+[Ball(q)])[:n+1])
    b=Jet(n,*bb)
    D=s*z/(1+s*c)
    d=1-D
    x=z*(1+i*s)/(1+s*c)
    t=s/(1+i*s)
    p=1-b*D
    y=x*x*b*(1-b)/d
    return s,c,b,D,d,x,t,p,y

def disk(c,b):
    # For complex |s|<=1/4 and the exact, already constructed polynomials.
    # Check even during construction to justify the truncated P, P_y bounds.
    def radius(v,base):
        return sum((Ball(x)-(base if i==0 else 0)).mag()/4**i for i,x in enumerate(v.a))
    require(radius(c,1)<Q(3,100),"|1-c|")
    require(radius(b,Q(1,2))<Q(1,5),"|b-1/2|")
    D=Q(107,400)
    require(Q(79,100)/(1-Q(103,400))<Q(107,100),"|x0|")
    require(Q(79,100)*(1+Q(3,400)/(1-Q(103,400)))<Q(107,100),"|x1|")
    require(Q(107,100)**2*(Q(1,4)+Q(1,25))/(1-D)<Q(1,2),"|y|")
    require(Q(7,10)*D < Q(1,5),"|bD|")
    require(Q(3,2)+Q(1,8)+Q(1,48)/(1-Q(1,8))<Q(5,3),"exp(1/2)")
    require(Q(107,100)*(1/(1-D)+Q(7,40))+2<4,"|F|")
    require((Q(2,5)*Q(6,5)+Q(7,10)*Q(1,3)*(1+D))*Q(5,3)<2,"|E|")

def lag(t,y):
    # P=sum_j A_j and derivative terms B_j=j A_j/y. No division by y.
    n=t.n
    A=P=Jet(n,Ball(1))
    R=Jet(n,Ball(0))
    for j in range(1,K+1):
        B=A*(1-(j-1)*t)/j
        A=B*y/j
        P=P+A
        R=R+B
    def widen(v):
        return Jet(n,*(Ball(x).widen(Q(2*4**i,factorial(K))) for i,x in enumerate(v.a)))
    return widen(P),widen(R)

def make(n,i,bb,q):
    s,c,b,D,d,x,t,p,y=geom(n,i,bb,q)
    disk(c,b)
    P,Py=lag(t,y)
    E=(2*b-1)*p*Py-b*t*d*P
    return E,Py,b,c,x,D,P

def stationary_coeffs(i):
    bb=[Ball(Q(1,2))]
    for j in range(1,J+1):
        E,Py,*_=make(j,i,bb,Q(0))
        require(all(Ball(x).lo<=0<=Ball(x).hi for x in E.a[:j]),"E vanishing coefficients")
        bb.append(-E[j]/(2*Py[0]))
    # The q term first affects x at order 7, hence E through order six is fixed.
    return bb

BB=[stationary_coeffs(i) for i in (0,1)]

def branch(i,q,n):
    E,Py,b,c,x,D,P=make(n,i,BB[i],q)
    require(all(Ball(x).lo<=0<=Ball(x).hi for x in E.a[:J+1]),"E consistency")
    U=Ball.box(0,Q(1,16))
    require(c.at(U).lo>Q(97,100) and c.at(U).hi<1,"real c")
    # b(s)=1/2+s*b_tail(s). Positivity of b_tail includes the endpoint s=0.
    require(b.at(U,1).lo>0 and b.at(U).hi<Q(7,10),"real b")
    F=P.logrel()-x*(ell(D)-b*(ell(b*D)-1))
    return F,E

def gap(q,n=N):
    f0,E0=branch(0,q,n)
    f1,E1=branch(1,q,n)
    g=1-ell(-Jet(n,0,1))+f1-f0
    require(all(Ball(x).lo<=0<=Ball(x).hi for x in g.a[:8]),"gap consistency")
    return g,E0,E1

def estimate(g,E0,E1,H):
    # Bound f(s)/s^m after cancelling its first m coefficients.
    def reduced(jet,m,M):
        tail=(M*4**m)*Q(4,H)**(jet.n+1-m)/(1-Q(4,H))
        v=jet.at(Ball.box(0,Q(1,H)),m)
        return v.widen(tail)
    v=reduced(g,8,9)
    # For integer indices P>=1, so |S|<=|E|. Cost after division by s^8.
    err=sum(reduced(e,J+1,2).mag()**2 for e in (E0,E1))/H**(2*J+2-8)
    return v.widen(err),err

# 4. Directed inequalities at the first sixteen switches.

Z,A=z,a
DGRID=1<<132

def trial(h,q):
    return 1-Z/(h+sum(ai/h**i for i,ai in enumerate(A))+Ball(q)/(h**6))

def signed_point(h,q,upper):
    box=trial(h,q)
    num=ceildiv((box.hi*DGRID).numerator,(box.hi*DGRID).denominator) if upper else (box.lo*DGRID)//1
    if h==1: l,r=Q(3,5),Q(5,8)
    elif h==2: l,r=Q(5,8),1-Q(11,60)
    else: l,r=1-Q(33,40*h),1-Q(11,20*(h+1))
    require(l<min(Q(num,DGRID),box.lo)<=max(Q(num,DGRID),box.hi)<r,"transition window")
    return num

def deleted_sign(n,P,D):
    # Generate j!*(B*Q0)^j H_j/H_0, H_j=[u^j](1-p+p*u)^(n-1)*exp(a*u).
    # p=P/DGRID, d=D/DGRID, a=A0/B, Q0=DGRID-P.
    Q0=DGRID-P
    A0=n*P*(P-D)
    B=DGRID*D
    R=P*B
    T=A0*Q0
    V=T*R
    prev,cur=0,1
    for j in range(n):
        if j==n-2: second=cur
        prev,cur=cur,((n-1-j)*R+T)*cur+j*V*prev
    return n*(n-1)*(B*Q0)**2*second-cur

def parameters(n,D):
    if n==1: return Ball(Q(D,DGRID)),Ball(1)
    l,r=D,DGRID
    while r-l>1:
        p=(l+r)//2
        sign=deleted_sign(n,p,D)
        if sign>0: l=p
        elif sign<0: r=p
        else: l=r=p
    p=Ball.box(Q(l,DGRID),Q(r,DGRID))
    q=1-p
    d=Ball(Q(D,DGRID))
    a=n*p*(p-d)/d
    # Undeleted mass now, with n instead of n-1 and without scaling.
    prev,cur=Ball(),q**n
    for j in range(n):
        prev,cur=cur,(((n-j)*p+a*q)*cur+a*p*prev)/((j+1)*q)
    return p,cur/(p**n)

def small_log(x):
    if x.lo>Q(3,2):
        x=1/x
        sign=-1
    else:
        sign=1
    u=1-x
    require(u.mag()<=Q(51,100), "small log domain")
    out=Ball(0)
    for j in range(142,0,-1):
        out=u*(out+Q(1,j))
    return (-sign*out).widen(Q(51,100)**143/Q(49,100))

def finite_gap(h,D):
    d=Ball(Q(D,DGRID))
    def term(n):
        p,B=parameters(n,D)
        return n*(p+small_log(d/p))+small_log(B)
    return term(h+1)-term(h)-h*small_log(Ball(Q(h+1,h)))

def sample(h,q,lower):
    D=signed_point(h,q,lower)
    gap=finite_gap(h,D)
    require(gap.hi<0 if lower else gap.lo>0,("finite sign",h,q,gap))
    return D,gap

# 5. Strict increase after the third switch.

def shape_check():
    # For [s^j] G, Laurent exponents have absolute value <=2j+1 for j<=7.
    for i in range(1,32): check(Q(i))
    print("Verified the six Laurent forms by 31 exact specializations.")
    require((J,N,K)==(6,30,45),"proof parameters")
    qinf=-4*gap(Q(0),8)[0][8]
    require(Q("0.0130258648211805237844")<qinf.lo<=qinf.hi<Q("0.0130258648211805237845"),"q_infinity")
    print("q_infinity",showrange(qinf.lo,qinf.hi,22))
    # Trial offsets on a 10^-9 grid, each tested by two directed inequalities.
    points=(19360494,12101229,11974058,12078961,12191756,12287628,12366332,12431020,
            12484725,12529850,12568211,12601178,12629788,12654835,12676936,12696576)
    for h,m in enumerate(points,1):
        l,r=Q(m,10**9),Q(m+1,10**9)
        dl,gl=sample(h,l,True)
        dr,gr=sample(h,r,False)
        require(dl<dr and gl.hi<0<gr.lo,"finite signs")
        print("h=%2d"%h,"q",showrange(l,r,9),"gap signs - +")
    require(points[0]>points[1]+1>points[2]+2,"first three")
    require(all(x+1<y for x,y in zip(points[2:],points[3:])),"ascending finite part")
    require(Q(points[0],10**9)>Q(19,1000) and Q(points[0]+1,10**9)<Q(20,1000),"q1 bracket")
    require(Q(points[1]+1,10**9)<qinf.lo<=qinf.hi<Q(13026,10**6),"upper bound")
    require(Q(points[2],10**9)>Q(11974,10**6),"lower bound")

    for q,sign in ((Q(126,10000),-1),(Q(131,10000),1)):
        v,err=estimate(*gap(q),16)
        bounds=(-116,-5) if sign==-1 else (9,109)
        require(bounds[0]<10**6*v.lo<=10**6*v.hi<bounds[1], "coarse q bracket")
        print("h>=16 q",q,"10^6 G/s^8",showrange(10**6*v.lo,10**6*v.hi,8))
    theta=Q(1,4)
    m=N-7
    derivative_tail=9*4**9*theta**(m-1)*(m-(m-1)*theta)/(1-theta)**2
    require(derivative_tail<Q(4173,10**9),"Cauchy derivative bound")
    print("derivative tail <=",showrange(derivative_tail,derivative_tail,12))
    for i in range(8):
        q=Ball.box(Q(1008+5*i,80000),Q(1013+5*i,80000))
        G,E0,E1=gap(q)
        _,err=estimate(G,E0,E1,16)
        derivative=Jet(N-9,*((j-8)*G[j] for j in range(9,N+1)))
        v=derivative.at(Ball.box(0,Q(1,16))).widen(derivative_tail)
        # err = B/16^6, with |G-Gbar|/s^8 <= B*s^6 at reciprocal integers.
        require(v.lo>Q(29,10**5) and 544*err<Q(92,10**9),"strict increase")
        print("q-box",i+1,"derivative",showrange(v.lo,v.hi,11),
              "544 B/16^6",showrange(544*err,544*err,12))
    for span in (Q(1,1000),Q(13026-11974,10**6)):
        require(Q(79,100)*(span+Q(2,5000))<Q(115,10**5),"comparison width")
    print("q1 > q2 > q3, q3 < q4 < ... -> q_infinity.")
    print("For h>=2: 0.011974 < q_h < 0.013026. See text for the deduction.")
    print("PASS")

if __name__=="__main__":
    shape_check()
