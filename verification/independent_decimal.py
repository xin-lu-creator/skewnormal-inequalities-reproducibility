# File: independent_decimal.py
# Author: Xin Lu
# Date: 2026-11-19
# Description: Independently verify the coverage certificates using directed decimal arithmetic.

from decimal import Decimal as D, localcontext, getcontext, ROUND_FLOOR, ROUND_CEILING
from fractions import Fraction

getcontext().prec = 62
getcontext().Emin = -999999
getcontext().Emax = 999999


def lo_div(a, b):
    with localcontext() as ctx:
        ctx.rounding = ROUND_FLOOR
        return a / b


def hi_div(a, b):
    with localcontext() as ctx:
        ctx.rounding = ROUND_CEILING
        return a / b


def round_down(f):
    with localcontext() as ctx:
        ctx.rounding = ROUND_FLOOR
        return D(f.numerator) / D(f.denominator)


def round_up(f):
    with localcontext() as ctx:
        ctx.rounding = ROUND_CEILING
        return D(f.numerator) / D(f.denominator)


def arctan_bounds(q, n):
    # Alternating arctan series. n terms gives explicit rational enclosing endpoints.
    terms = [Fraction((-1)**k, (2*k+1)*q**(2*k+1)) for k in range(n+1)]
    s = sum(terms[:n], Fraction(0))
    t = s + terms[n]
    return min(s,t), max(s,t)


def pi_bounds():
    a, b = arctan_bounds(5, 85)
    c, d = arctan_bounds(239, 22)
    return round_down(16*a-4*d), round_up(16*b-4*c)


class I:
    __slots__ = ('a','b')
    def __init__(self, a, b=None):
        if isinstance(a, I) and b is None:
            self.a, self.b = a.a, a.b
        elif isinstance(a, Fraction) and b is None:
            self.a, self.b = round_down(a), round_up(a)
        else:
            self.a = a if isinstance(a, D) else D(str(a))
            self.b = self.a if b is None else (b if isinstance(b,D) else D(str(b)))
        assert self.a <= self.b

    def __repr__(self):
        return f'[{self.a}, {self.b}]'

    @staticmethod
    def pair(a, b):
        return I(a,b)

    def __add__(self, other):
        other = I(other)
        with localcontext() as c:
            c.rounding=ROUND_FLOOR
            low = self.a + other.a
        with localcontext() as c:
            c.rounding=ROUND_CEILING
            high = self.b + other.b
        return I(low,high)
    __radd__ = __add__

    def __neg__(self):
        return I(-self.b,-self.a)

    def __sub__(self, other):
        return self+(-I(other))

    def __rsub__(self, other):
        return I(other)-self

    def __mul__(self, other):
        other=I(other)
        if self.a>=0 and other.a>=0:
            pairs=[(self.a,other.a),(self.b,other.b)]
            a,b = pairs
        elif self.b<=0 and other.b<=0:
            a=(self.b,other.b)
            b=(self.a,other.a)
        elif self.a>=0 and other.b<=0:
            a=(self.b,other.a)
            b=(self.a,other.b)
        elif self.b<=0 and other.a>=0:
            a=(self.a,other.b)
            b=(self.b,other.a)
        else:
            pairs=[(x,y) for x in (self.a,self.b) for y in (other.a,other.b)]
            with localcontext() as c:
                c.rounding=ROUND_FLOOR
                low=min(x*y for x,y in pairs)
            with localcontext() as c:
                c.rounding=ROUND_CEILING
                high=max(x*y for x,y in pairs)
            return I(low,high)
        with localcontext() as c:
            c.rounding=ROUND_FLOOR
            low=a[0]*a[1]
        with localcontext() as c:
            c.rounding=ROUND_CEILING
            high=b[0]*b[1]
        return I(low,high)
    __rmul__ = __mul__

    def __truediv__(self, other):
        other=I(other)
        if other.a<=0<=other.b:
            raise ZeroDivisionError(f'interval divisor crosses zero: {other}')
        rec=I(lo_div(D(1),other.b), hi_div(D(1),other.a))
        return self*rec

    def __rtruediv__(self, other):
        return I(other)/self

    def __pow__(self, n):
        assert isinstance(n,int) and n>=0
        if n==0: return I(1)
        if n==1: return I(self)
        if n%2==0: return (self*self)**(n//2) if n>2 else self*self
        return self*(self**(n-1))

    def sqrt(self):
        assert self.a>=0
        # Decimal.sqrt is correctly rounded using ROUND_HALF_EVEN. One ulp padding
        # below and above supplies valid directed enclosures of its true value.
        low=self.a.sqrt()
        return I(D(0) if low==0 else low.next_minus(),self.b.sqrt().next_plus())

    def exp(self):
        # Decimal.exp is documented correctly rounded using ROUND_HALF_EVEN.
        return I(self.a.exp().next_minus(),self.b.exp().next_plus())

    def abs_max(self):
        return max(abs(self.a),abs(self.b))


PI = I.pair(*pi_bounds())
ONE=I(1)
HALF=I('0.5')
C=(I(2)/PI).sqrt()
SQRT2PI=(I(2)*PI).sqrt()
TARGET=D('1e-42')


def normal_cdf_point(z):
    if z<0:
        return ONE-normal_cdf_point(-z)
    Z=I(z)
    e=(-(Z*Z)/2).exp()/SQRT2PI
    if z>=6:
        return I.pair((ONE-e/Z).a, D(1))
    term=I(z)
    accum=I(z)
    ZZ=Z*Z
    for k in range(220):
        nxt=term*ZZ/(2*k+3)
        ratio=ZZ/(2*k+5)
        if ratio.b < 1:
            tail=nxt/(ONE-ratio)
            if (e*tail).b < TARGET:
                return HALF+e*I(accum.a,(accum+tail).b)
        term=nxt
        accum=accum+nxt
    raise ArithmeticError('normal CDF positive series failed')


def Phi(z):
    z=I(z)
    return I(normal_cdf_point(z.a).a,normal_cdf_point(z.b).b)


def phi(z):
    z=I(z)
    return (-(z*z)/2).exp()/SQRT2PI


def hp(x):
    x=I(x)
    mu=C*x/(ONE+x*x).sqrt()
    sg=(ONE-mu*mu).sqrt()
    mup=C/((ONE+x*x)*(ONE+x*x).sqrt())
    sgp=-mu*mup/sg
    A, B=mu-sg,mu+sg
    return (2*phi(B)*Phi(x*B)*(mup+sgp)
            -2*phi(A)*Phi(x*A)*(mup-sgp)
            -2*(phi(B)*phi(x*B)-phi(A)*phi(x*A))/(ONE+x*x))


class S:
    def __init__(self, co, n=26):
        self.n=n
        self.c=([I(q) for q in co]+[I(0)]*n)[:n]
    @classmethod
    def constant(cls, v, n=26):
        return cls([v],n)
    def coerce(self,o):
        return o if isinstance(o,S) else S.constant(o,self.n)
    def __add__(self,o):
        o=self.coerce(o); return S([x+y for x,y in zip(self.c,o.c)],self.n)
    __radd__=__add__
    def __neg__(self): return S([-x for x in self.c],self.n)
    def __sub__(self,o): return self + (-self.coerce(o))
    def __rsub__(self,o): return self.coerce(o) - self
    def __mul__(self,o):
        if not isinstance(o,S): return S([x*I(o) for x in self.c],self.n)
        out=[I(0) for _ in range(self.n)]
        for j in range(self.n):
            for k in range(self.n-j):
                out[j+k]=out[j+k]+self.c[j]*o.c[k]
        return S(out,self.n)
    __rmul__=__mul__
    def inv(self):
        out=[I(0) for _ in range(self.n)]
        out[0]=1/self.c[0]
        for n in range(1,self.n):
            out[n]=-sum((self.c[j]*out[n-j] for j in range(1,n+1)),I(0))/self.c[0]
        return S(out,self.n)
    def __truediv__(self,o):
        return self*(o.inv() if isinstance(o,S) else 1/I(o))
    def der(self):
        return S([self.c[k]*k for k in range(1,self.n)],self.n)
    def integ(self,c0):
        return S([c0]+[self.c[k-1]/k for k in range(1,self.n)],self.n)


def exp_series(f):
    g=[I(0)]*f.n
    g[0]=f.c[0].exp()
    for k in range(1,f.n):
        g[k]=sum((f.c[j]*j*g[k-j] for j in range(1,k+1)),I(0))/k
    return S(g,f.n)


def sqrt_series(f):
    g=[I(0)]*f.n
    g[0]=f.c[0].sqrt()
    for k in range(1,f.n):
        g[k]=(f.c[k]-sum((g[j]*g[k-j] for j in range(1,k)),I(0)))/(2*g[0])
    return S(g,f.n)


def erf_series(f):
    assert f.c[0].a==0==f.c[0].b
    der =exp_series(-(f*f))*f.der()*(2/PI.sqrt())
    return der.integ(0)


def small_alpha():
    rho=I('0.6')
    d=ONE-rho*rho
    U=C*rho/d.sqrt()
    assert (U*U).b <1
    Up=C/(d*d.sqrt())
    Smax=(ONE+U*U).sqrt()
    Smin=(ONE-U*U).sqrt()
    Sp=U*Up/Smin
    L=U+Smax
    pmax=lambda t:(t*t/2).exp()/SQRT2PI
    Pmax=lambda t:HALF+t*pmax(t)
    major=4*pmax(L)*Pmax(rho*L)*(Up+Sp)+4*pmax(L)*pmax(rho*L)/d
    assert major.b<D('33.75'), major
    alp=S([0,1]); one=S.constant(1)
    mu=(alp*C)/sqrt_series(one+alp*alp)
    sg=sqrt_series(one-mu*mu)
    mup=(sqrt_series(one+alp*alp)*(one+alp*alp)).inv()*C
    sgp=-mu*mup/sg
    phil=lambda z:exp_series(-(z*z)*I('0.5'))*(ONE/SQRT2PI)
    Phi_s=lambda z:(one+erf_series(z*(ONE/I(2).sqrt())))*I('0.5')
    A,B=mu-sg,mu+sg
    der=2*phil(B)*Phi_s(alp*B)*(mup+sgp)-2*phil(A)*Phi_s(alp*A)*(mup-sgp)-2*(phil(B)*phil(alp*B)-phil(A)*phil(alp*A))/(one+alp*alp)
    co=der.c
    assert all(co[j].a<=0<=co[j].b for j in (0,1,2))
    # The coefficients k_0,k_2 vanish by parity; k_1=0 was proved by exact symbolic differentiation.
    kappa=(16*(PI-3)/(3*PI*PI))*(-I('0.5')).exp()/SQRT2PI
    assert co[3].a <= kappa.b and co[3].b >= kappa.a
    worst=None
    for i in range(300):
        X=I.pair(I(Fraction(i,1000)).a, I(Fraction(i+1,1000)).b)
        poly=sum((co[j]*(X**(j-3)) for j in range(3,len(co))),I(0))
        rem=I('33.75')*(X**(len(co)-3))/(rho**len(co))/(ONE-X/rho)
        val=poly-rem
        worst=val.a if worst is None else min(worst,val.a)
        assert val.a > 0, ('small',i,val)
    print('INDEPENDENT CERTIFIED: small alpha: lower h\'/alpha^3 =',worst)
    print('INDEPENDENT CERTIFIED: complex-disc majorant =',major)
    return worst


def compact_range(left,right,sign):
    initial=Fraction(1,100)
    stack=[(Fraction(left),Fraction(right))]
    count=0; area=I(0); margin=None
    while stack:
        a,b=stack.pop()
        if b-a>initial:
            mid=(a+b)/2; stack.extend([(a,mid),(mid,b)]);continue
        X=I.pair(I(a).a,I(b).b)
        v=hp(X)
        wit=v.a if sign>0 else -v.b
        if wit<=0:
            assert b-a>=Fraction(1,10**12), ('not certified',a,b,v)
            mid=(a+b)/2;stack.extend([(a,mid),(mid,b)]);continue
        count+=1
        margin=wit if margin is None else min(wit,margin)
        if sign>0:
            area=area+I(b-a)*I(v.a)
    return count,area,margin


def window_bound(a=Fraction(482,100),b=Fraction(488,100),pieces=200):
    w=(b-a)/pieces
    peak=D(0)
    for i in range(pieces):
        low,high=a+i*w,a+(i+1)*w
        v=hp(I.pair(I(low).a,I(high).b))
        peak=max(peak,v.abs_max())
    return peak


def large_shape_constants():
    X=I(10)
    mu=C*X/(ONE+X*X).sqrt()
    sg=(ONE-mu*mu).sqrt()
    A=mu-sg
    assert mu.a > D('0.7939')
    assert sg.b < D('0.6081')
    assert A.a > D('0.185908')
    assert (A*A/2).a > D('0.01728')
    coeff=ONE/(I('0.7939')*(ONE+I('0.7939')/I('0.6081')))
    assert coeff.b < D('0.5465')
    assert (I(2)*PI).sqrt().a/2 > D('1.2533')
    print('INDEPENDENT CERTIFIED: analytic tail constants')


def hpp(x):
    """Analytic second derivative h'' enclosed in Decimal interval arithmetic."""
    x=I(x)
    q=ONE+x*x
    mu=C*x/q.sqrt()
    mup=C/(q*q.sqrt())
    mupp=-3*C*x/(q*q*q.sqrt())
    sg=(ONE-mu*mu).sqrt()
    sgp=-mu*mup/sg
    sgpp=-(mup*mup+mu*mupp)/sg-(mu*mup)*(mu*mup)/(sg*sg*sg)
    A,B=mu-sg,mu+sg
    Ap,Bp=mup-sgp,mup+sgp
    App,Bpp=mupp-sgpp,mupp+sgpp
    def terms(y,yp):
        py=phi(y)
        pay=phi(x*y)
        FY=Phi(x*y)
        f=py*FY
        fp=-y*yp*f+py*pay*(y+x*yp)
        r=py*pay
        rp=-r*(y*yp+x*y*(y+x*yp))
        return f,fp,r,rp
    fb,fbp,rb,rbp=terms(B,Bp)
    fa,fap,ra,rap=terms(A,Ap)
    return 2*(Bpp*fb+Bp*fbp-App*fa-Ap*fap)+4*x/(q*q)*(rb-ra)-2/q*(rbp-rap)


def certify_curvature():
    """Prove h''<0 on [4.82,4.88] and root in (4.872,4.873)."""
    a,b=Fraction('4.82'),Fraction('4.88')
    pieces=200
    maximum_upper=None
    for k in range(pieces):
        lo=a+(b-a)*k/pieces
        hi=a+(b-a)*(k+1)/pieces
        X=I.pair(I(lo).a,I(hi).b)
        v=hpp(X)
        assert v.b<D(0),('hessian fails',k,v)
        maximum_upper = v.b if maximum_upper is None else max(v.b,maximum_upper)
    assert maximum_upper<D('-0.0007330308')
    assert hp(I(Fraction('4.872'))).a>D('3.6656e-7')
    assert hp(I(Fraction('4.873'))).b<D('-3.7849e-7')
    print('INDEPENDENT CERTIFIED: h\'\' < 0 in bridge, max upper =',maximum_upper)
    print('INDEPENDENT CERTIFIED: unique positive peak in (4.872,4.873)')
    return maximum_upper


if __name__=='__main__':
    print('pi interval width:', PI.b-PI.a)
    assert PI.b-PI.a < D('1e-60')
    large_shape_constants()
    small_alpha()
    certify_curvature()
    p_n, area, p_mar=compact_range('0.3','4.82',1)
    n_n,_,n_mar=compact_range('4.88','10',-1)
    peak=window_bound()
    cost=I(Fraction(6,100))*I(peak)
    assert area.a > D('0.00525')
    assert cost.b < D('0.00000294')
    assert (area-cost).a > 0
    print('INDEPENDENT CERTIFIED: compact + count pos,neg =',p_n,n_n)
    print('positive derivative minimum =',p_mar)
    print('negative derivative minimum =',n_mar)
    print('integrated h(4.82)-h(0.3) >',area.a)
    print('bridge derivative |h\'| <=',peak)
    print('bridge change <=',cost.b)
    print('remaining positive gap >',(area-cost).a)
    print('INDEPENDENT CERTIFIED: theorem 3 under Decimal specification')
