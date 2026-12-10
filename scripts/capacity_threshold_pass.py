"""Exact improved logarithmic-capacity certificates.

All roots are rational pairs in millionths, with nonreal roots paired with
conjugates. Discovery used numerical optimization; verification uses only
outward-rounded integer interval arithmetic and exact integer powers.

Run from the repository root: python3 scripts/capacity_threshold_pass.py
"""
import json
from check_capacity_bracket import Bounds, UNIT, ONE, TWO, FOUR, arc_box

LOWER = [(1397459, 0), (1367243, 0), (1228579, 128071), (1083212, 268879), (932501, 404193),
 (773937, 522159), (608515, 614831), (440672, 678581), (274744, 714606), (110754, 725079),
 (-50984, 706645), (-203581, 656142), (-338313, 576578), (-450717, 474432),
 (-539307, 353891), (-631555, 73645), (-600646, 218292), (1452883, 0), (1301402, 61764),
 (1156273, 198147), (1008749, 338093), (854241, 465914), (691851, 572008),
 (524575, 650349), (357338, 699835), (192634, 723130), (29306, 719787), (-129022, 685368),
 (-273587, 619591), (-397392, 527973), (-498153, 416309), (-635398, 0), (-619987, 146661),
 (-573639, 287654)]
UPPER = [(986677, 0), (1397266, 0), (1262695, 90400), (1105544, 245961), (949728, 394184),
 (788144, 520036), (620521, 617120), (451256, 684632), (281649, 724922), (112063, 735536),
 (-52078, 714536), (-204718, 663199), (-340801, 584415), (-455973, 481610),
 (-546233, 358979), (-640187, 74959), (-608374, 221599), (1447438, 0), (1335323, 263),
 (1184213, 167692), (1027861, 322244), (869904, 460449), (704830, 572343),
 (535846, 654406), (366624, 708215), (196569, 734156), (28919, 728965), (-130178, 692498),
 (-275107, 627035), (-401263, 535775), (-504444, 422472), (-644212, 0), (-628185, 149083),
 (-580975, 291792)]


def root_inside(real, imag, h, k):
    den = real.square() + imag.square()
    x, y = ONE - FOUR*real/den, FOUR*imag/den
    mod = (x.square()+y.square()).sqrt_nonnegative()
    re_sqrt = ((mod+x)/TWO).sqrt_nonnegative()
    small = ((ONE+mod-TWO*re_sqrt)/FOUR).sqrt_nonnegative()
    large = ((ONE+mod+TWO*re_sqrt)/FOUR).sqrt_nonnegative()
    # Exact powers of endpoint rationals avoid fixed-point underflow for
    # the relatively large denominators of the candidate slopes.
    return (small.lo > 0 and
            small.lo**k * (small.lo+large.lo)**h > UNIT**(h+k))


def certify(h, k, raw_roots, above):
    roots = [(Bounds.ratio(x,10**6),Bounds.ratio(y,10**6),bool(y))
             for x,y in raw_roots]
    degree = sum(2 if paired else 1 for _,_,paired in roots)
    if above:
        if not all(root_inside(x,y,h,k) for x,y,_ in roots):
            raise ArithmeticError('unproved upper-root inclusion')

    def bracket(test):
        lo,hi=UNIT//2,UNIT
        if test(lo) or not test(hi):
            raise ArithmeticError('invalid initial bracket')
        while hi-lo>1:
            mid=(lo+hi)//2
            if test(mid): hi=mid
            else: lo=mid
        return lo,hi

    lo,_=bracket(lambda v: v**k*(UNIT**h+2*v**h)>=UNIT**(h+k))
    _,hi=bracket(lambda v: 2*v**(h+k)>=UNIT**(h+k))
    stack=[(lo,hi,0)]; count=depth_max=0
    worst = None
    while stack:
        low,high,depth=stack.pop();passed=False
        try:
            x,y=arc_box(Bounds(low,high),h,k); product=ONE
            for a,b,paired in roots:
                dx=(x-a).square()
                product=product*(dx+(y-b).square())
                if paired: product=product*(dx+(y+b).square())
            passed=product.lo>UNIT if above else product.hi<UNIT
        except ArithmeticError:
            pass
        if passed:
            count+=1;depth_max=max(depth_max,depth)
            bound=product.lo if above else product.hi
            if worst is None: worst=bound
            elif above: worst=min(worst,bound)
            else: worst=max(worst,bound)
        else:
            if depth >= 40:
                raise ArithmeticError((low,high,depth))
            mid=(low+high)//2
            if not low<mid<high:
                raise ArithmeticError('no interior subdivision point')
            stack.extend([(low,mid,depth+1),(mid,high,depth+1)])
    return dict(b_numerator=h,b_denominator=k,degree=degree,
                direction='above' if above else 'below',
                intervals=count,max_depth=depth_max,
                modulus_squared_bound_numerator=worst,
                modulus_squared_bound_denominator=UNIT,
                upper_roots_inside=degree if above else None)

if __name__ == '__main__':
    records=[certify(3773,10000,LOWER,False),certify(3777,10000,UPPER,True)]
    print(json.dumps({'certified_bracket':['1.3773','1.3777'],
                      'arithmetic':'integer dyadic intervals at 80 bits',
                      'checks':records},indent=2))
