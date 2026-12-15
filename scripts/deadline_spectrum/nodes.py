"""Generate validated geometric input to the FLINT checker. Run with Sage Python."""
from sage.all import RealIntervalField, QQ
from pathlib import Path
import mpmath as mp
import multiprocessing, os, sys
from concurrent.futures import ProcessPoolExecutor
R=RealIntervalField(668)
d=R('1.3775246297516415785858472570018700196221')
C=d
b=C-1
h0=-2*b*R(2).log()/C
M=1/(C*(R(2)**(2/C)-1).sqrt())
# The other center is the negative-axis endpoint radius (U^2-1)/4.
lo,hi=QQ(2),QQ(3)
for _ in range(420):
    m=(lo+hi)/2
    val=(R(m)-1)*R(m)**b
    if val>2:hi=m
    else:
        assert val<2
        lo=m
hp=((R(lo,hi)**2-1)/4).log()
from functools import lru_cache
@lru_cache(None)
def rule(n):
    def leg(x):
        a,b=R(1),x
        for k in range(2,n+1):
            a,b=b,((2*k-1)*x*b-(k-1)*a)/k
        return b,n*(a-x*b)/(1-x*x)
    mp.mp.dps=170
    last=R(-1)
    result=[]
    for v in mp.gauss_quadrature(n,'legendre')[0]:
        x=R(str(v))+R(-1,1)*R(10)**-150
        assert last<x and x<1 and leg(R(x.lower()))[0]*leg(R(x.upper()))[0]<0
        last=x
        result.append((x,2/((1-x*x)*leg(x)[1]**2)))
    assert len(result)==n
    return result

def panels():
    a=QQ(0)
    part=[]
    while a<6:
        width=min(6-a,QQ(1),QQ((R(62)*R(a).cosh()).lower().floor())/1000)
        assert R(width)/R(a).cosh()<=R('.06201')
        part.append((a,a+width))
        a+=width
    return [(QQ(i),QQ(i+1)) for i in range(-306,-6)]+[(-b,-a) for a,b in reversed(part)]+part+[(QQ(i),QQ(i+1)) for i in range(6,116)]

def node(X,w):
    v=X.exp()
    c=1/(1+v*v).sqrt()
    s=v*c
    si=2*s*c
    co=c*c-s*s
    def eq(h):
        r=h.exp()
        a=1-4*r*co
        i=4*r*si
        m=(a*a+i*i).sqrt()
        if a<0:
            q=((m-a)/2).sqrt()
            u=i/(2*q)
        else:
            u=((m+a)/2).sqrt()
            q=i/(2*u)
        y=((1+m+2*u)/4).sqrt()
        x=r/y
        k=1-b*(y-x)/(x+y)
        den=C+k*u/m
        return h-y.log()+b*(x+y).log(),den,k*q/m/den
    if X< -104:
        # |h''|<28 by Cauchy on the real arc. Angle is 2 atan v.
        t=2*v.arctan()
        delta=M*t+R(-14,14)*t*t
        p=M+R(-28,28)*t
    else:
        h=R(0)
        for _ in range(9):
            f,den,_=eq(h)
            h=R((h-2*f/den).center())
        e=R(10)**-101
        assert eq(h-e)[0]<0 and eq(h+e)[0]>0
        h=(h-e).union(h+e)
        delta=h-h0
        p=eq(h)[2]
    # Enclose each quantity by an explicit decimal ball around a binary midpoint.
    def ball(x):
        t=x.center().str(digits=49,truncate=False)
        pad=abs(R(t))*R(10)**-40+R(10)**-180
        assert abs(x-R(t))<pad
        return t
    other=(h0+delta-hp)/2 if X>0 else R(0)
    # Absolute rounding for other, which can be smaller than 1e-100.
    tail=[R(0),R(1)] if X<0 else [other.sinh(),other.cosh()]
    def endball(x):
        t=x.center().str(digits=49,truncate=False)
        assert abs(x-R(t))<R(10)**-98+abs(R(t))*R(10)**-40
        return t
    return ' '.join([ball(x) for x in [X,w,v,c,s,si,p,(delta/2).sinh(),(delta/2).cosh(),h0+delta]]+[endball(x) for x in tail])

def block(args):
    k,n=args
    a,b=panels_list[k]
    return '\n'.join(node((a+b+(b-a)*u)/2,(b-a)*w/2) for u,w in rule(n))
if __name__=='__main__':
    panels_list=panels()
    print('panels',len(panels_list),flush=True)
    orders=[60,36]
    for n in orders:rule(n)
    with ProcessPoolExecutor(max_workers=int(os.getenv('WORKERS',12)),mp_context=multiprocessing.get_context('fork')) as ex:
        for n in orders:
            with open('mesh%d'%n,'w') as out:
                for row in ex.map(block,((j,n) for j in range(len(panels_list)))):
                    print(row,file=out)
            print('wrote',n,flush=True)
