"""Exact polynomial and rational comparisons for the late-tail obstruction.
"""
from fractions import Fraction as F
from math import prod, factorial
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from capacity_threshold_pass import UPPER, root_inside
from check_capacity_bracket import Bounds, UNIT, ONE, arc_box

def require(t):
    if not t:
        raise ArithmeticError("late-tail certificate failed")

def crossing(fn):
    left, right = UNIT // 2, UNIT
    require(not fn(left) and fn(right))
    while right - left > 1:
        middle = (left+right)//2
        if fn(middle):
            right = middle
        else:
            left = middle
    return left, right

def verify_boundary():
    h,k = 3773,10000
    roots = [(Bounds.ratio(x,10**6), Bounds.ratio(y,10**6), bool(y)) for x,y in UPPER]
    require(sum(1 + paired for a,b,paired in roots) == 64)
    require(all(root_inside(x,y,h,k) for x,y,_ in roots))
    lo,_ = crossing(lambda z:z**k * (UNIT**h + 2*z**h) >= UNIT**(h+k))
    _,hi = crossing(lambda z:2*z**(h+k) >= UNIT**(h+k))
    stack = [(lo,hi,0)]
    count = depth_max = 0
    lower = None
    while stack:
        left,right,depth = stack.pop()
        try:
            x,y = arc_box(Bounds(left,right),h,k)
            v = ONE
            for a,b,paired in roots:
                dx = (x-a).square()
                v = v*(dx+(y-b).square())
                if paired:
                    v = v*(dx+(y+b).square())
            if v.lo*400 > 361*UNIT:
                count += 1
                depth_max = max(depth_max,depth)
                lower = v.lo if lower is None else min(lower,v.lo)
                continue
        except ArithmeticError:
            pass
        middle = (left+right)//2
        require(left<middle<right and depth<40)
        stack.extend([(left,middle,depth+1),(middle,right,depth+1)])
    print('roots 64, intervals', count, 'depth', depth_max)
    print('minimum certified squared modulus', lower, '/', UNIT)
    require(lower*400 > 361*UNIT)

def verify_point():
    t = -F(25,14)
    P = abs(prod((t-F(x,10**6))**2+F(y,10**6)**2 if y else t-F(x,10**6)
                 for x,y in UPPER))
    require(F(19,20)/(F(1,2)**64)>P>F(19,20)/(F(1,2)*F(51,100)**64))
    require(F(2,5)**10000 * F(9,5)**3777 < F(999,2000)**10000)
    require(F(68,100)**13777 * 2**7554 < 1)
    a=F(19,20)
    require((a-F(14,17))/(1-a*F(14,17))>F(1,2))
    d=F(1,10**5)
    require((F(999,2000)+9*d)/(F(1,2)-d)<F(1249,1250))
    # (51/99)^20 < 1/200000 implies harmonic weight > 1/20.
    require(F(51,99)**20 < d/2)
    # e^36 > 3072*(900000)^2
    require(sum(F(36**i, factorial(i)) for i in range(81))>3072*900000**2)
    print('point, patch and cutoff inequalities passed')

if __name__ == '__main__':
    verify_point()
    verify_boundary()
