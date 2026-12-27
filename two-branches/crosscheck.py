"""Extra tests of locate.py. They are not prerequisites of uniform.py.

At k=10^20 the same Taylor certificate as in uniform.py, restricted to a
shorter interval, gives expected signs independently of the score comparison.
A separate rational Bessel sum verifies the positions of the test inputs.
"""
from fractions import Fraction as Q
import formal
import uniform as U
import locate as A

def check(t,msg):
    if not t:raise ArithmeticError(msg)

def small():
    # Six trial brackets. Verify the actual signs using the full finite sums.
    left=[618076558848248186647753,736566450506701855541565,
          801975720215016848455664,841550305710096599662586,
          867980441225874914463193,886865783730354207025364]
    for k,x in enumerate(left,1):
        for i in (0,1):
            d=Q(x+i,10**24)
            a,b,u,v=U.score_enclosure(k,d,steps=132)
            c,e,y,z=U.score_enclosure(k+1,d,steps=132)
            check(0<c-b<=e-a<3,('exponent',k,i))
            if i==0:
                check(z<u*U.expneg(e-a,63),('lower sample',k))
            else:
                check(y>v*U.expneg(c-b,64),('upper sample',k))
            check(A.candidates(A.Rational(d))==(k,k+1),('retained',k,i))
            check(A.locate(d)==k+i,('comparison',k,i))
    print('12 near-transition rational tests passed')

def boundaries():
    for k in (1,2,3,16,10**20):
        l,r=A.thresholds(k)
        check((l,r)==((Q("0.019"),Q("0.020")) if k==1 else
                       (Q("0.011974"),Q("0.013026"))),'thresholds')
        t=Q(1,5000)
        check(A.screen(k,l-t,l)==(k,),'left equality')
        check(A.screen(k,r,r+t)==(k+1,),'right equality')
        check(A.screen(k,l,l+t)==(k,k+1),'left overlap')
        check(A.screen(k,r-t,r)==(k,k+1),'right overlap')
    print('20 screening boundary tests passed')

def lag():
    for n in (2,4,12,40):
        for y in (Q(0),Q(1,19),Q(9,5),Q(2)):
            a,r,b=U.scaled_lag(n,y/n)
            for L in (10,24,65):
                p,q=A.lag_short(n,y,L)
                check(0<=Q(a,b)-p<Q(1,1<<L),('P',n,y,L))
                check(0<=Q(r,n*b)-q<Q(1,1<<L),('Py',n,y,L))
    print('48 fixed-point P and P_y tests passed')

def independent_z():
    digits=('789978421343567958156639618145091871093629284686874708725543'
            '777950312023950007647033076922453250377402455909448055527403'
            '850959108071251710273849547314037874469137201002542369515155')
    a,b=int(digits),10**len(digits)
    def v(num):
        # Exact common denominator through the first omitted term i=90.
        z=num*num
        s,t=b-2*num,1
        for j in range(1,91):
            s*=(2*j*b)**2
            t*=z
            p=t*((1+4*j)*b-2*num)
            if j==90:return s,s+2*p
            s+=p
    check(v(a)[0]>0>v(a+1)[1],'independent z')
    return Q(a,b),Q(a+1,b)

H=4096
qlow,qhigh=Q("0.0129"),Q("0.0130259")

def restricted_tail():
    # Reuse the analytic bounds in uniform.py. Only the real interval shrinks.
    coeff=U.coefficients()
    for q in (qlow,qhigh):
        G,e0,e1=U.gap_model(coeff+[U.interval(q)])
        v=G[U.N]
        R=U.interval(0,Q(1,H))
        for j in range(U.N-1,7,-1):
            v=v*R+G[j]
        a=(e0*e0+e1*e1).bound()
        v=v+U.I(-a,a)/H**2
        check(v.r<0 if q==qlow else v.l>0,('refined bound',q))
        print('h>=4096, q=',q,'gap/s^8',v)
    print('h>=4096: .0129 < sixth-order residual < .0130259')

def large():
    k=10**20
    l,r=independent_z()
    coeff=formal.coefficients()
    # Bound y0=k+sum a_i/k^i by exact linear combinations of Laurent powers.
    lo=hi=Q(k)
    for i,p in enumerate(coeff):
        for j,c in p.p.items():
            a=c*(2*l-1)**j/(k**i)
            b=c*(2*r-1)**j/(k**i)
            lo+=min(a,b)
            hi+=max(a,b)
    def sample(x):
        target=Q(x)
        z=(l+r)/2
        y=(lo+hi)/2+target/k**6
        den=1<<620
        d=Q(((1-z/y)*den)//1,den)
        low=k**6*(l/(1-d)-hi)
        upp=k**6*(r/(1-d)-lo)
        tol=Q(1,10**8)
        check(target-tol<low<=upp<target+tol,'constructed offset')
        return d,low,upp
    for x,i in [('0.0125',0),('0.01302595',1)]:
        d,low,upp=sample(x)
        a,b=A.thresholds(k)
        check(a<low<=upp<b,'inside narrow screen')
        check(upp<qlow if i==0 else low>qhigh,'side of switch')
        check(A.candidates(A.Rational(d))==(k,k+1),('large retained',x))
        n=A.locate(d)
        check(n==k+i,('large sign',x,n))
        print('k=10^20, scaled offset within 10^-8 of %s, winner %d'%(x,n))
        print('input',d)
    for x,i in [('0.0115',0),('0.0135',1)]:
        d,low,upp=sample(x)
        check(upp<qlow if i==0 else low>qhigh,'side of switch')
        check(A.candidates(A.Rational(d))==(k+i,),('immediate decision',x))
    print('k=10^20, both immediate screening decisions passed')

if __name__=='__main__':
    boundaries()
    small()
    lag()
    restricted_tail()
    large()
    print('PASS')
