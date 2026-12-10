"""Exact D=1 normalization to L>=4 at the critical slope.

One-change starts at L=1,2 must have opposite signs at the two orientations,
since at a fair coin agreeing signs force a constant opposite tail. Row 1
cancels identically. Flip all outputs so row 2 has positive zero-start sign.
The signed mass divided by 2pq in x=2p-1 is then x/2 through row 2.

The packet, dot-product and omitted-tail bounds are exactly those in
scripts/critical_startup_eight.py, with r=floor(b*L), degrees 0..15.
The test vectors below need no floating point. After row 4 every survivor
is attainable by row 4 alone, so one can erase the earlier polynomial.
A separately balanced startup splits L=1 by orientation and L=2,3 by
opposite orientation conventions, ignoring the extra toss at L=3.
"""
from math import comb, factorial

K=120
def depth(l):return 3777*l//10000
S=K-1+depth(K)
def packets(l):
    r=depth(l)
    for j in range(r+1):
        v=[comb(l-1+j,k) for k in range(16)]
        for _ in range(r-j):
            v=[x-y for x,y in zip(v,[0]+v)]
        yield comb(r,j),tuple(x << (S-l+1-r) for x in v)

def rows(l):
    states={(0,)*16}
    for c,v in packets(l):
        states={tuple(t+(i+h-c if k%2==0 else i-h)*x
                      for k,(t,x) in enumerate(zip(s,v)))
                for s in states for i in range(c+1) for h in range(c+1)}
    return states

def verify():
    if not (3*(K+2)**15<4*(K+1)**15 and
            all(depth(l)==3773*l//10000 for l in range(1,5))):
        raise ArithmeticError
    W=rows(4)
    P={tuple(x+y+((1<<(S-1)) if j==1 else 0)
             for j,(x,y) in enumerate(zip(v,w))) for v in rows(3) for w in W}
    print("distinct prefixes",len(P))
    atoms=[t for l in range(5,K+1) for t in packets(l)]
    for d in [[1],[0,1],[80,4,-6,-1,1],[-80,24,1,-5,1,1],
              [80,24,-1,-5,-1,1],[-80,11,11,-4,-3,1,1],
              [80,11,-11,-4,3,1,-1],[-80,0,7,-1,-1],
              [0,-175517,0,92636,0,-48780,0,27763,0,-15939,0,8444,0,-3677,0,1000]]:
        def dot(v,h=0,z=1):return sum(x*y for x,y in zip(v[h::z],d[h::z]))
        bound=sum(c*max(abs(dot(v,0,2)),abs(dot(v,1,2))) for c,v in atoms)
        bound+= (3<<(S-K))*sum(abs(x)*(2*K+2)**j//factorial(j)+1
                               for j,x in enumerate(d))
        P={v for v in P if abs(dot(v))<=bound}
        print("remaining",len(P))
    if not P<=W:raise ArithmeticError
    print("All surviving prefixes are attainable by row 4 alone.")
if __name__=='__main__':verify()
