"""Replay exceptional local specializations in the paper over Q_l(u,pi).
u^2=N a non-square unit, pi^2=l. Order of coefficients 1,u,pi,u*pi.
Input s is exact. Lift the square root once through 10 digits, using no predicted
tame values. Compare leading units using the original slots, without the closed residue formula.
"""
from fractions import Fraction as Q
from itertools import product
from functools import lru_cache
from collections import Counter
if not __debug__: raise RuntimeError("do not disable assertions")
def vp0(x):
    if not x:return 10**6
    a,b,j=x.numerator,x.denominator,0
    while a%ell==0:
        a//=ell
        j+=1
    while b%ell==0:
        b//=ell
        j-=1
    return j

class K:
    def __init__(self,a=0,b=0,c=0,d=0):
        self.v=a.v if isinstance(a,K) else tuple(map(Q,(a,b,c,d)))
    def __add__(self,b):
        return K(*(x+y for x,y in zip(self.v,K(b).v)))
    __radd__=__add__
    def __neg__(self): return K(*(-x for x in self.v))
    def __sub__(self,b):return self+-K(b)
    def __rsub__(self,b):return K(b)+-self
    def __mul__(self,b):
        if not isinstance(b,K):return K(*(x*b for x in self.v))
        z=[Q(0)]*4
        for i,x in enumerate(self.v):
            for j,y in enumerate(b.v):
                z[i^j]+=x*y*(N if i&j&1 else 1)*(ell if i&j&2 else 1)
        return K(*z)
    __rmul__=__mul__
    def __pow__(self,e):
        if e<0:return self.inv()**(-e)
        if e<=1:return self if e else K(1)
        y=self**(e//2)
        return (y*y)*self if e%2 else y*y
    def conj(self,k):return K(*(x*(-1)**((i&k).bit_count()) for i,x in enumerate(self.v)))
    def inv(self):
        y=self.conj(1)*self.conj(2)*self.conj(3)
        t=(self*y).v
        assert not any(t[1:]) and t[0]
        return y*(1/t[0])
    def __truediv__(self,b):return self*K(b).inv()
    def __rtruediv__(self,b):return self.inv()*b
    def ord(self):return min(2*vp0(x)+i//2 for i,x in enumerate(self.v))
    def res(self):
        assert self.ord()>=0
        return tuple((x.numerator*pow(x.denominator,-1,ell))%ell for x in self.v[:2])

pi=K(0,0,1)
@lru_cache(None)
def roots(l,n):
    return {((i*i+n*j*j)%l,2*i*j%l):K(i,j) for i,j in product(range(l),repeat=2)}
def sqrtlift(x):
    v=x.ord()
    if v%2:return None
    t=x/pi**v
    z=roots(ell,N).get(t.res())
    if z is None:return None
    for j in range(1,10):
        b=((t-z*z)/(2*z*pi**j)).res()
        z=z+K(*b)*pi**j
    r=z*pi**(v//2)
    assert (r*r-x).ord()>=v+10
    return r
def tame(f,g):
    f,g=K(f),K(g)
    i,j=f.ord(),g.ord()
    assert max(abs(i),abs(j))<15
    z=(-1)**(i*j%2)*f**j/g**i
    return z.res()
def sign(x):
    assert x in ((1,0),(ell-1,0)),x
    return 1 if x[0]==1 else -1
def prod_sign(pairs):
    t=K(1)
    for f,g in pairs:t=t*K(*tame(f,g))
    return sign(t.res())
def setup(l):
    global ell,N
    ell=l
    N=next(x for x in range(2,l) if pow(x,(l-1)//2,l)==l-1)
def samples(a,s,h=None):
    U=4*s+a
    W=a*s+4
    if any(not any(f.v) for f in (s,U,W,1+s,1-s)):
        return []  # special point outside the chart for unit evaluations
    z=W/(s*U)
    r=sqrtlift(z)
    if r is None:return []
    rows=[]
    for R in (r,-r):
        assert (R*R-z).ord()>=z.ord()+10
        assert min((1+R).ord(),(1-R).ord())<R.ord()+9
        assert max((1+R).ord(),(1-R).ord())<R.ord()+9
        p=(1-R)/(1+R)
        v=[sign(tame(-1,s)),sign(tame(-1,U))]
        hv=prod_sign([(p,s),(-1,1+s)])
        e=s.ord()
        expected=(-1)**(e%2) if e else ((-1)**(U.ord()%2) if s.res()==(ell-1,0) else 1)
        assert hv==expected
        if h is not None:
            assert h*h==a+4 and h%ell
            L=1+s*R**2
            assert L.ord()<10+e+2*R.ord()
            t=prod_sign([(2/(h*(1+R)),s),(R,L),(-1,h)])
            exp=K(1)
            if e>0:exp=K(Q(h,2))**U.ord()
            if e<0:exp=K(Q(2,h))**(W.ord()-e)
            assert t==sign(exp.res()), (a,h,ell,s.v,e,W.ord(),t,exp.res())
            v.append(t)
        rows.append((hv,*v))
    assert rows[0]==rows[1]
    return rows

def test(a,l,s0,h=None):
    setup(l)
    ref=next(K(i,j)**2 for i,j in product(range(l),repeat=2)
             if (K(i,j)**2).res() not in [(0,0),(1,0),(l-1,0)])
    base=samples(a,ref,h)[0]
    got=samples(a,s0+pi,h)[0]
    assert set(base)=={1}
    print("a=%3d l=%2d s=%2d+pi reference=%s special=%s"%(a,l,s0,base,got))
    return got
print("Order of columns: H, theta_s, theta_U, and when specified J. Both signs of R.")
for a,l,r in [(7,3,11),(9,5,13),(13,3,17),(21,17,5),(45,41,7)]:
    assert test(a,l,-1)==(-1,1,-1)
    assert test(a,r,1)==(1,1,-1)
for h,l,r in [(8,3,5),(16,7,3),(32,3,17),(64,31,11)]:
    a=h*h-4
    assert test(a,l,0,h)==(-1,-1,-1,1)
    assert test(a,r,0,h)==(-1,-1,-1,-1)
assert test(12,3,0,-4)[-1]==1
cnt=Counter()
for h in (-4,8,16):
    a=h*h-4
    for l in (3,5,7,11):
        setup(l)
        for e in (-2,-1,1,2):
            for b in (0,1,-1):
                if e<0 and b:continue
                for x in (1,-1,K(0,1)):
                    s=K(b)+x*pi**e
                    rows=samples(a,s,h)
                    for row in rows:
                        if a==12:assert row[-1]==1
                        cnt[a,s.ord()>0,s.ord()<0]+=1
print("extra points grouped by a, w(s)>0, w(s)<0:",sorted(cnt.items()))
print("PASS. Arithmetic samples only. General proof in the paper.")
