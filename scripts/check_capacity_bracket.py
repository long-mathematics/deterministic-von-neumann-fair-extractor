"""Check the two monic-polynomial bounds using outward-rounded dyadic intervals.

The roots below are fixed rational data. No polynomial fit, root finder or
floating-point calculation is needed to verify the bounds.
"""
from dataclasses import dataclass
from math import isqrt

UNIT = 1 << 80


@dataclass(frozen=True)
class Bounds:
    lo: int
    hi: int

    @classmethod
    def ratio(cls, numerator, denominator=1):
        return cls(numerator*UNIT//denominator, -(-numerator*UNIT//denominator))

    def __add__(self, other):
        return Bounds(self.lo+other.lo, self.hi+other.hi)

    def __sub__(self, other):
        return Bounds(self.lo-other.hi, self.hi-other.lo)

    def __mul__(self, other):
        products = [a*b for a in (self.lo, self.hi) for b in (other.lo, other.hi)]
        return Bounds(min(products)//UNIT, -(-max(products)//UNIT))

    def __truediv__(self, other):
        if other.lo <= 0:
            raise ArithmeticError("Denominator enclosure reaches zero")
        return self * Bounds(UNIT**2//other.hi, -(-UNIT**2//other.lo))

    def square(self):
        low = 0 if self.lo <= 0 <= self.hi else min(self.lo**2, self.hi**2)//UNIT
        return Bounds(low, -(-max(self.lo**2, self.hi**2)//UNIT))

    def sqrt_nonnegative(self):
        # The argument represents a known nonnegative quantity on the
        # physical arc. Intersect its enclosure with the nonnegative axis.
        if self.hi < 0:
            raise ArithmeticError("No nonnegative value in enclosure")
        return Bounds(isqrt(max(0, self.lo)*UNIT), isqrt(self.hi*UNIT)+1)

    def power(self, exponent):
        result = ONE
        base = self
        while exponent:
            if exponent & 1:
                result = result*base
            base = base.square()
            exponent //= 2
        return result


ONE = Bounds.ratio(1)
TWO = Bounds.ratio(2)
FOUR = Bounds.ratio(4)
# Millionths of the real and imaginary parts; each nonreal entry also
# contributes its conjugate. Each list defines a monic degree-16 polynomial.
LOWER = [(1403540,0),(1072487,0),(948583,0),(-397074,0),
         (663991,280108),(-359283,180996),(-249176,336426),
         (391805,426764),(-76676,442043),(142520,477134)]
UPPER = [(1375907,0),(-414890,0),(1022562,70269),(679533,309700),
         (-375689,188164),(-261833,349605),(-84321,459882),
         (398591,451984),(141205,499097)]


def arc_box(u, h, k):
    small = u.power(h)
    large = ONE/u.power(k) - small
    a = (ONE+small.square()-large.square())/TWO
    den = small.square()*large.square()
    real = (a-TWO*a.square()+small.square())/den
    imag = (ONE-TWO*a)*(small.square()-a.square()).sqrt_nonnegative()/den
    return real, imag


def root_inside(real, imag, h, k):
    # For w = 1-4/t, p and q = (1 +/- sqrt(w))/2.
    den = real.square()+imag.square()
    x, y = ONE-FOUR*real/den, FOUR*imag/den
    mod = (x.square()+y.square()).sqrt_nonnegative()
    re_sqrt = ((mod+x)/TWO).sqrt_nonnegative()
    small = ((ONE+mod-TWO*re_sqrt)/FOUR).sqrt_nonnegative()
    large = ((ONE+mod+TWO*re_sqrt)/FOUR).sqrt_nonnegative()
    return (small.power(k)*(small+large).power(h)).lo > UNIT


def check(h, k, roots, above):
    roots = [(Bounds.ratio(x, 10**6), Bounds.ratio(y, 10**6), bool(y))
             for x, y in roots]
    if above and not all(root_inside(x,y,h,k) for x,y,_ in roots):
        raise ArithmeticError("A root was not certified inside the excluded set")
    # Both physical endpoints solve monotone rational equations. Bisect
    # exactly on the dyadic grid to enclose them from the outer sides.
    def bracket(test):
        lo, hi = UNIT//2, UNIT
        while hi-lo > 1:
            mid = (lo+hi)//2
            if test(mid):
                hi = mid
            else:
                lo = mid
        return lo, hi

    lo, _ = bracket(lambda v: v**k * (UNIT**h+2*v**h) >= UNIT**(h+k))
    _, hi = bracket(lambda v: 2*v**(h+k) >= UNIT**(h+k))
    stack = [(lo, hi, 0)]
    count = depth_max = 0
    while stack:
        low, high, depth = stack.pop()
        passed = False
        try:
            x, y = arc_box(Bounds(low, high), h, k)
            product = ONE
            for a, b, paired in roots:
                dx = (x-a).square()
                product = product*(dx+(y-b).square())
                if paired:
                    product = product*(dx+(y+b).square())
            passed = product.lo > UNIT if above else product.hi < UNIT
        except ArithmeticError:
            # A coarse interval can straddle zero in a positive denominator.
            pass
        if passed:
            count += 1
            depth_max = max(depth_max, depth)
        else:
            if depth >= 40:
                raise ArithmeticError(f"Uncertified subinterval {low}, {high}")
            mid = (low+high)//2
            stack.extend([(low, mid, depth+1), (mid, high, depth+1)])
    print(f"b={h}/{k}: boundary polynomial modulus strictly "
          f"{'above' if above else 'below'} one on {count} intervals "
          f"(maximum depth {depth_max})")
    if above:
        print("All 16 roots of the upper certificate lie in the excluded interior")


if __name__ == "__main__":
    check(3, 8, LOWER, False)
    check(19, 50, UPPER, True)
