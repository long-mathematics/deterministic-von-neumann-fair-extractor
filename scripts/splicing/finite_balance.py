#!/usr/bin/env python3
"""Exact certificate for finite groups at allowance one.

If a finite set of positive run lengths balances separately under deadlines
L+1+floor(3777 L/10000), then its largest member is at most 15.
The polynomial of one initial orientation must be symmetric as well.
No symmetry of the decision rule is assumed. Python standard library only.
"""
from math import comb, isqrt
from fractions import Fraction


def require(test):
    if not test:
        raise ArithmeticError("certificate failed")


def suffix(length):
    return 3777 * length // 10000


def contour():
    # h(z) = 1/2 + sum_j a[j] z^(1-2j)/scale.
    # Symmetries z -> -z and conjugation reduce to the first quadrant.
    # z=(1+it)/(1-it), 0<=t<=1, has derivative of modulus <=2.
    scale = 100000
    a = (102000, 22730, -5855, 3142, -2048, 1408, -948, 570, -253)
    n = 4096
    lip = sum(abs(x * (1-2*j)) for j, x in enumerate(a))
    error = (lip + n - 1) // n
    for i in range(n):
        # At the midpoint t=v/u use z=(c+is)/d, with exact integer powers.
        u, v = 2*n, 2*i+1
        c, s, d = u*u-v*v, 2*u*v, u*u+v*v
        powers = [(1, 0)]
        for _ in range(15):
            x, y = powers[-1]
            powers.append((x*c-y*s, y*c+x*s))
        den = d**15
        x = y = 0
        for j, r in enumerate(a):
            k = abs(1-2*j)
            mul = r * d**(15-k)
            x += mul * powers[k][0]
            y += mul * powers[k][1] * (1 if j == 0 else -1)
        # Round both distances up in units of 1/scale, covering the cell.
        small, large = sorted(
            isqrt(((x+sign*(scale//2)*den)**2 + y*y)//den**2) + 1 + error
            for sign in (-1, 1))
        require(large < 2 * scale)
        require(small**50 * (small + large)**19 < 99500**50 * scale**19)
    # Thus the geometric-series upper bound is < 2*0.995/0.005 = 398.
    require(51**304 > 398 * 50**304)


def costs(row, d):
    # row[k-1]=F(p^k q^(h-k)), 1<=k<h. Sum the orientation bounds
    # at each length 1<=L<d. Lower rows follow by p+q=1.
    table = {len(row)+1: row}
    while len(row) > 1:
        row = [x+y for x, y in zip(row, row[1:])]
        table[len(row)+1] = row
    values = []
    for length in range(1, d):
        r = suffix(length)
        z = table[length+1+r]
        values.append(sum(comb(r, j) * abs(z[length+j-1]) for j in range(r+1)))
    return values


def leading(w):
    # Split the leading coefficient using a palindromic sequence w.
    d = len(w)
    require(w == w[::-1] and sum(w) > 0)
    row = [(-1)**k * sum(w[k:]) for k in range(1, d)]
    for _ in range(suffix(d-1)):
        # Extend from degree t to t+1 by F(p^t q)=0 and Pascal inversion.
        v = [0]
        for x in reversed(row):
            v.append(x-v[-1])
        row = v[::-1]
    return [Fraction(2*x, sum(w)) for x in costs(row, d)]


def basic(d):
    if d == 3:
        return [1, 2, 1]
    if d == 5:
        return [1, 6, 6, 6, 1]
    # Coefficients of (1+12x+4x^2+12x^3+x^4)(1+x)^(d-5).
    w = [1, 12, 4, 12, 1]
    for _ in range(d-5):
        w = [x+y for x, y in zip(w+[0], [0]+w)]
    return w


# Left halves of additional palindromic splits, omitting initial zeros.
EXTRA = {
    18: (27161, 99590, 209057, 320993, 391776),
    20: (66185, 239397, 519636, 857159, 1164254, 1347673),
    22: (215891, 863564, 1994071, 3416165, 4742535, 5544990),
    24: (-64230, 128460, 1284598, 4023307, 8389540, 13640792, 18423382, 21283015),
    26: (1168058, 5840288, 16352808, 33238692, 53945840, 73140505, 84749265),
    28: (2013277, 11302046, 35099829, 78820524, 141489860, 213229108, 277027576, 314759602),
    30: (8421503, 46556893, 143020868, 318545912, 568287414, 852593424, 1104459071, 1253082212),
    32: (16179574, 93523846, 305802466, 734224465, 1424768988, 2341129883, 3342351955, 4208519250, 4713368757),
    34: (60689829, 364138974, 1213796581, 2938682839, 5715927414, 9387505871, 13382419349, 16826619186, 18829696694),
    36: (-1036573, 4146292, -4837340, 0, 292637211, 1590662657, 5060224086, 11968651864, 23006066195, 37559537806, 53387207766, 67036750223, 74977896758),
    38: (287308060, 2080142115, 8171231796, 22892324705, 50820373723, 94299247893, 150797475421, 211731606546, 264036312836, 294395604684),
    40: (-52070201, 0, 1819658657, 10889030766, 38471642780, 100941115496, 214671069707, 386975397650, 606821858956, 841060094616, 1040572132966, 1155876579710),
    42: (2146406840, 16492884369, 68674038629, 204012991156, 481068209142, 950909870984, 1626501549589, 2455593026487, 3314197340225, 4031398118044, 4441191608952),
    44: (-661579648, 0, 18893810019, 109101382442, 381423239377, 1008880392380, 2194952373865, 4098051767751, 6729874865683, 9872053665501, 13064734382148, 15698562274312, 17192877603835),
    46: (293305, -2879944, 12321246, -29689077, 43202982, -37282730, 16508394, -1649451, -824726, 0, 0, 15385847956, 123845610646, 543827202762, 1712968715960, 4301784606188, 9089856015722, 16675523709690, 27085833758810, 39456803803406, 51990785311371, 62313447510366, 68164914617779),
    48: (114131171, -329712271, 177537376, 177537376, 177537376, 73629010119, 559915951211, 2371084193705, 7281473306542, 17946842869185, 37383232203196, 67819307258983, 109204195174485, 158028361430878, 207225929145077, 247588792155108, 270416827113105),
    50: (-9461244128, 0, 387490382554, 2589216640896, 10296214664452, 30562010190368, 73850339371136, 151967438831589, 273548041056963, 438210110424692, 631959297420970, 826847719277367, 986559686189011, 1076831524164626),
    52: (-115943961, 579719806, -811607728, 0, 0, 0, 385172668393, 3311420995512, 15642438971103, 53122302977728, 143856626597641, 327614953120093, 647431495110385, 1132699711746582, 1778095645045003, 2527693249010033, 3274847918761155, 3883448160337514, 4226249761972725),
}

# Each tuple is a functional on the H = N+suffix(N-1) row, indexed by
# 1<=k<H. Trailing zeros are omitted. They force the next coefficient
# of the symmetric polynomial, one lower and one upper bound at a time.
FUNCTIONALS = {
    18: (
        (-25596648, 12193440, -5350362, 2104212, -704058, 174984, -13240, -17234, 12936, -5604, 1677, -330, 33),
        (3174444, -1763580, 940576, -478686, 230724, -104312, 43680, -16653, 5642, -1638, 384, -65, 6),
    ),
    20: (
        (1077596000, -474133960, 184083996, -57386156, 9471550, 4313550, -5611060, 3705812, -1851912, 746560, -242000, 60360, -10439, 949),
        (-4167324920, 2410167056, -1348870512, 727389806, -375999914, 185128102, -86135426, 37492400, -15067984, 5493384, -1772184, 487509, -107679, 17061, -1463),
        (-409093525, 214241665, -110107509, 55425679, -27217765, 12953115, -5917015, 2561137, -1033107, 380175, -124080, 34515, -7689, 1224, -105),
        (-3714500, 2288132, -1352078, 764218, -411502, 209950, -100776, 45084, -18564, 6916, -2275, 637, -143, 23, -2),
        (6532000, -2282612, 726915, -206967, 51306, -10650, 1739, -199, 12),
        (-3714500, 1634380, -698326, 291346, -119510, 48450, -19380, 7548, -2788, 940, -275, 65, -11, 1),
    ),
}


def force_top(n, target):
    # Write J = sum_i X_i (pq)^i, normalized with X_(n/2)=1.
    h = n + suffix(n-1)
    for step, f in enumerate(FUNCTIONALS[n]):
        i = n//2 - 1 - step//2
        row = list(f) + [0] * (h-1-len(f))
        # b[j] = F((pq)^j) by padding to degree h.
        b = [0] + [sum(comb(h-2*j, k)*row[j+k-1] for k in range(h-2*j+1))
                   for j in range(1, n//2+1)]
        require(not any(b[:i]))
        fixed = sum(c*b[n//2-r] for r, c in enumerate(target[:step//2+1]))
        bound = sum(costs(row, n))
        sign = (-1)**step
        require(sign*b[i] > 0)
        # If X_i is at least one integer step too high (or low), then
        # F(J)>bound, independent of coefficients of lower degree.
        require(fixed + (target[step//2+1]+sign)*b[i] > bound)


def possible_sets(d, required):
    # In F_2, sum_{L in S} p^L = sum_i (X_i mod 2) p^i (1+p)^(i-1).
    # Bit L-1 corresponds to run length L.
    masks = [0]
    for j in range(d//2):
        i = d//2-j
        v = sum((comb(i-1, k) % 2) << (i+k-1) for k in range(i))
        if j >= len(required):
            masks += [m ^ v for m in masks]
        elif required[j] % 2:
            masks = [m ^ v for m in masks]
    return masks


def main():
    contour()
    print("Contour excludes degree >= 304.")
    universal = {d: sum(leading(basic(d))) for d in range(3, 304) if d not in (4, 6)}
    require(max(universal.values()) < 2)
    require(max(universal[d] for d in range(54, 304)) < 1)
    print("Leading bounds below 2 for 3 <= d < 304 except d=4,6, below 1 for d >= 54.")
    required = {18: [1, 2], 20: [1, 2, 3, 3]}
    for d in range(18, 54, 2):
        u = list(EXTRA[d])
        u = [0]*(d//2-len(u)) + u
        bounds = leading(u + u[::-1])
        if sum(bounds) < 1:
            print("Degree", d, "excluded directly.")
            continue
        top = required.get(d, [1])
        if d in required:
            force_top(d, top)
        masks = possible_sets(d, top)
        maximum = max(sum(x for k, x in enumerate(bounds) if (mask >> k) & 1)
                      for mask in masks)
        require(maximum < 1)
        print("Degree", d, "excluded on", len(masks), "parity masks. Bound", maximum)


if __name__ == "__main__":
    main()
