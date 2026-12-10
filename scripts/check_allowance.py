#!/usr/bin/env python3
"""Exact rational checks for a critical-slope rule with D = 48 - 2*b.

Analytic facts and the construction are proved in logarithmic_capacity_fair_extraction.tex.
No solver and no floating-point arithmetic are used here.
"""
from fractions import Fraction as F
from math import comb

M = 47
lo, hi = F(3773,10000), F(3777,10000)
cut = F(67,100)
rho = F(635,1000)


def test(value):
    if not value:
        raise ArithmeticError("failed inequality")


def geom():
    # Endpoints via monotonicity. Ω contains the open disk of radius .68.
    test(F(68,100)**(10000+3777) * 2**(2*3777) < 1)
    for r, upper in ((F(71,100),False),(F(72,100),True)):
        exp = 3773 if upper else 3777
        test((r**10000 * (1+2*r)**exp > 1) == upper)
    for r, upper in ((F(83,100),False),(F(84,100),True)):
        exp = 3773 if upper else 3777
        test((r**10000 * F(8,5)**exp > 1) == upper)
    r, y, sig = F(71,100), F(76,100), F(8,5)
    test((r*r+F(172,100)**2)**5 / (r*r*F(172,100)) < 600)
    test(F(178,100)**5 / (F(83,100)**2 * F(3,10)) < 600)
    test(F(1,2)/r**2 + hi*F(76,100)*(F(1,2)+F(84,100)/(2*y)+2) < 2)
    test(F(8,5)**6223 * F(76,100)**10000 > 1)
    test(F(84,100)**2 + F(24,100)**2 -
         2*F(84,100)*F(24,100)*F(94,100) < F(65,100)**2)
    test((1+lo)*F(28,100)*r /
         (F(172,100)*F(244,100)*F(14,10)) > F(4,100))
    test(F(244,100)**7 < 4**5)
    # Response estimates after the common Hardy bound.
    test((10*F(1,6)*600*4*4*20*F(5,8)**M)**2*1000 < F(3,1000)**2)
    test(6*600*40*10*cut**M < F(1,100))
    test(1/r+2*rho/(cut-rho)<40)
    test(1/(cut*r*(sig-1/cut)/2)<40)
    test(2*(1/F(68,100)**2-1)+F(21,10) < F(9,2))
    test((1+F(21,10)*F(50,18))/F(68,100)**2 < 15)
    test(1/(4*cut**2*F(68,100)) < F(82,100))
    test(2*(1/F(68,100)**2-1)+F(7,2)/F(68,100) < 8)
    test((1+cut)/(4*cut**2)<1)
    # Bounds on both contributions given by the potential.
    test(F(6,160)+F(23,10)*160*F(1,100)**2+F(1,100)<F(85,1000))
    test(F(9,200)+F(23,10)*200*F(3,1000)**2*3+F(3,1000)<F(1,8))


def startup_eight():
    # Positive counts by number of additional zeros in the zero orientation.
    rows = [(0,), (0,), (1,), (0,1), (1,0), (0,0), (1,)]
    signed=[0]*9
    for length,row in enumerate(rows,1):
        r = len(row)-1
        test(r <= lo*(length-1))
        padding = 8-length-1-r
        test(padding >= 0)
        for j,count in enumerate(row):
            test(0 <= count <= comb(r,j))
            for h in range(padding+1):
                weight=length+j+h
                add=(2*count-comb(r,j))*comb(padding,h)
                signed[weight]+=add
                signed[8-weight]-=add
    test(not any(signed))
    print("Signed counts through length 7 vanish at horizon 8.")


def first_row():
    bounds = []
    masses = []
    for j in range(1,M+1):
        t = F(j,M)
        q = 1-t
        mass = comb(M,j)*t**j*q**(M-j)
        test(mass >= F(1,10))
        masses.append(mass)
        if j <= 7:
            test(1-2*t >= cut)
            top = 0
            for h in range(j+1):
                coeff = 1 if h==0 else F(9,2) if h==1 else 15*2**h
                top += coeff*sum(comb(5,z)*comb(36-2*h,j-h-2*z)
                                 for z in range(6) if 2*z<=j-h)
            bound = F(top,comb(M,j))
        else:
            area = sum((comb(14,h)*t**h*q**(14-h))**2 for h in range(15))
            bound = q*area/((1+2*t*q)*mass)
        bounds.append(bound)
        test(bound < F(87,100))
        if j<M:
            test((1-bound-F(85,1000))*comb(M,j) > F(11,10))
        else:
            test(bound==0)
    print("Maximum first-row main-term bound:",max(bounds))
    print("Attained in finite check at j =",1+bounds.index(max(bounds)))
    print("Checked all 47 positive weights, including the endpoint.")


if __name__ == "__main__":
    geom()
    startup_eight()
    first_row()
    print("All finite inequalities passed.")
