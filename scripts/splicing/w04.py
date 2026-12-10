"""Uniform first-row estimates for N=4, 3<=M<=4."""
from fractions import Fraction as Q
from math import comb, factorial

alpha={
  3:[0,0,66,99],
  4:[0,0,52,83,100],
}
scale = 10**6
def bounds(u):
    # u in [0.29,0.50], S = u^(-1/(1+b)), 29/40 < 1/(1+b) < 8/11
    def floor_pow(n,d):
        p,q=u.numerator,u.denominator
        rhs=scale**d*q**n
        f=p**n
        l,h=scale,3*scale
        while l+1<h:
            m=(l+h)//2
            if m**d*f<=rhs:l=m
            else:h=m
        if not l**d*f<=rhs<h**d*f:raise ArithmeticError
        return Q(l,scale)
    return floor_pow(29,40),floor_pow(8,11)+Q(1,scale)

def cosine(u,s):
    return (1+(2*u-1)*s*s)/(2*u*s)

def cum(u,m,j):
    raw=[comb(m,k)**2*u.numerator**(2*k)*(u.denominator-u.numerator)**(2*(m-k)) for k in range(m+1)]
    return Q(sum(raw[:j]),sum(raw))

def bound(lo,hi,r,y,m,j):
    t=Q(alpha[m][j],100)
    err=max(abs(cum(lo,m,j)-t),abs(cum(hi,m,j)-t))
    return err/(comb(m,j)*r**(5+j)*y**(m-j+2))

def cosbounds(t):
    c=sum((-1)**k*t**(2*k)/factorial(2*k) for k in range(12))
    return (c,c+t**24/factorial(24))

def verify():
    # Extremal endpoint and seam bounds from the certified parameter interval.
    if not (71**10000*242**3777 < 100**13777 and
            72**10000*244**3773 > 100**13773):
        raise ArithmeticError("negative endpoint")
    if not (Q(165,100)**13777<2**10000<Q(166,100)**13773):
        raise ArithmeticError("seam")
    if not (cosbounds(Q(28,32))[0]>Q(61,100)):
        raise ArithmeticError("first angle")

    angles=[cosbounds(Q(i,32)) for i in range(28,101)]
    grid=[(Q(i,1000),bounds(Q(i,1000))) for i in range(290,501)]
    ranges=[]
    for cl,ch in [(angles[i+1][0],a[1]) if i+1<len(angles) else (-1,a[1]) for i,a in enumerate(angles)]:
        boxes=[]
        for (lo,(l1,h1)),(hi,(l2,h2)) in zip(grid,grid[1:]):
            if cosine(lo,h1)>ch or cosine(hi,l2)<cl:continue
            boxes.append((lo,hi,lo*l1,(1-hi)*l2))
        ranges.append(boxes)
    for m in alpha:
        for j in range(1,m+1):
            def total(lo,hi,r,y):
                return bound(lo,hi,r,y,m,j)+bound(1-hi,1-lo,y,r,m,j)
            E=Q(3,4)*sum(max((total(*a)**2 for a in row),default=Q(0)) for row in ranges)/96
            print(m,j, "upper squared norm <", 1+(E*10**8).__floor__(), "/ 10^8")
            if E>=Q(7,200):raise ArithmeticError

if __name__=='__main__':verify()
