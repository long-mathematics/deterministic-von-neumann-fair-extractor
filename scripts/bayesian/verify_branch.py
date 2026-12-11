#!/usr/bin/env python3
"""Exact integer/rational witness check for the Bayesian L=7 startup splice.

The replacement was obtained by mixed-integer optimization; this checker
certifies feasibility, fairness preservation and strict cost differences,
not global optimality. No third-party dependencies.
"""
from fractions import Fraction
from math import comb, factorial

# Original (suffix zero count, positive count, continuation count), by depth.
ORIGINAL = [
    [(0,0,1)],
    [(0,0,1)],
    [(0,0,1),(1,0,1)],
    [(0,0,1),(1,0,2),(2,0,1)],
    [(0,0,1),(1,0,3),(2,0,3)],
    [(0,0,1),(1,0,4),(2,0,5),(3,0,3)],
    [(0,0,1),(1,0,5),(2,0,9),(3,0,8),(4,2,1)],
    [(0,0,1),(1,0,6),(2,0,14),(3,0,4),(4,0,9),(5,1,0)],
    [(0,0,1),(1,0,7),(2,0,20),(3,0,18),(4,0,13),(5,0,9)],
    [(0,0,1),(1,0,8),(2,0,27),(3,0,38),(4,0,7),(5,0,22),(6,9,0)],
    [(0,1,0),(1,0,9),(2,0,35),(3,0,65),(5,0,29),(6,0,22)],
    [(1,9,0),(2,0,44),(3,0,100),(5,0,12),(6,0,51),(7,21,1)],
    [(2,44,0),(3,0,144),(6,0,63),(7,0,52),(8,1,0)],
    [(3,0,144),(6,0,23),(7,0,115),(8,52,0)],
    [(3,144,0),(4,0,69),(7,0,138),(8,115,0)],
    [(4,69,0),(7,0,69),(8,138,0)],
    [(8,69,0)],
]

# Replacement pairs (positive, continuation) at changed (depth, zero count).
CHANGES = {
    (9,0):(1,0),
    (10,0):(0,0), (10,1):(0,8),
    (11,1):(8,0), (11,2):(0,43), (11,7):(20,2),
    (12,2):(39,4), (12,3):(0,143), (12,7):(0,53), (12,8):(2,0),
    (13,2):(4,0), (13,3):(0,147), (13,7):(0,116), (13,8):(53,0),
    (14,3):(147,0), (14,4):(0,71), (14,7):(0,139), (14,8):(116,0),
    (15,4):(71,0), (15,5):(0,1), (15,7):(0,70), (15,8):(139,0),
    (16,5):(1,0), (16,8):(70,0),
}

def choose(n, k):
    return comb(n,k) if 0 <= k <= n else 0

def verify(tree):
    """Check flow and return padded positive Hamming-class counts."""
    padded = [0]*17
    prev = {}
    for m in range(17):
        curr = {}
        for k in range(m+1):
            a,c = tree.get((m,k),(0,0))
            w = 1 if m == 0 else prev.get(k-1,0)+prev.get(k,0)
            assert isinstance(a,int) and isinstance(c,int)
            assert a >= 0 and c >= 0 and a+c <= w, (m,k,a,c,w)
            assert m < 16 or c == 0
            curr[k] = c
            for j in range(17):
                padded[j] += a*choose(16-m,j-k)
        prev = curr
    return padded

def beta_weight(a,h,t):
    return Fraction(factorial(2*a-1)*factorial(a+h-1)*factorial(a+t-1),
                    factorial(a-1)**2*factorial(2*a+h+t-1))

def cost(tree,a):
    # Complementary orientations have equal integrated mass.
    return sum(2*c*beta_weight(a,7+k,1+m-k)
               for (m,k),(_,c) in tree.items())

def main():
    original = {(m,k):(a,c) for m,row in enumerate(ORIGINAL) for k,a,c in row}
    replacement = {**original, **CHANGES}
    assert verify(original) == verify(replacement)
    for a,expected in [(2,Fraction(-1077,185910725)),
                       (10,Fraction(12991,11856729402))]:
        before,after = cost(original,a),cost(replacement,a)
        assert before-after == expected
        print(f"Beta({a},{a}): {float(before):.10f} -> {float(after):.10f}; "
              f"exact saving {before-after}")
    print("Exact flow, padded output counts, and rational cost checks passed.")

if __name__ == "__main__":
    main()
