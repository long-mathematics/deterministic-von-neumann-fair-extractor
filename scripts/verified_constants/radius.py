"""Arb certificate for the unrestricted slope. Run with python-flint 0.9.0."""
from flint import arb as R, acb as C, ctx
from pathlib import Path
from fractions import Fraction as Q
import json

if not __debug__:
    raise RuntimeError("Run without -O")
ctx.prec = 840
root = Path(__file__).resolve().parent / 'witnesses'
lo, hi = [json.loads((root / ('slope-'+k+'.json')).read_text()) for k in ('lower','upper')]
pairs = lo['exponents']
assert pairs == hi['exponents'] and lo['degree'] == hi['degree'] == 75
assert len(lo['coef']) == len(hi['coef']) == 76+len(pairs)
J, K = map(max, zip(*pairs))


def powers(z, n):
    p = [C(1)]
    for _ in range(n):
        p.append(p[-1]*z)
    return p


def certify(t, offset, stride):
    b = R(lo['b']) + t*(R(hi['b'])-R(lo['b']))
    c = [R(x)+t*(R(y)-R(x)) for x,y in zip(lo['coef'],hi['coef'])]
    A = R(2)**(1/(1+b))
    tip = A*A/4
    alpha = R.pi()/(2*(R.pi()-((1+b)*(A*A-1).sqrt()).atan()))
    H = c[0]+sum(c[76:])

    def data(v):
        S = A*(1+v)
        h = A*(v-(-b*v.log1p()).expm1())
        S2, h2 = S*S, h*h
        return tip*v*(2+v)-(2*S2-1)*h2/4, S2*h2*(S2-1)*(1-h2)/4, (S2-h2)/4

    def residual(v, edge=False):
        u,w2,m = data(v)
        w = w2.nonnegative_part().sqrt() if edge else w2.sqrt()
        s = C(tip+u,w)
        p = C(c[75])
        for a in c[74::-1]:
            p = p*s+a
        z = C(-u,-w)/tip
        if edge and 0 in z:
            r = abs(z).upper()
            return abs(p.real-m.log())+sum(abs(a)*r**(j*alpha+k) for a,(j,k) in zip(c[76:],pairs))
        rp, ap = powers(z,K), powers((alpha*z.log()).exp(),J)
        return abs(p.real-m.log()+sum(a*(ap[j]*rp[k]).real for a,(j,k) in zip(c[76:],pairs)))
    l, r = R(0), R(1)
    def h(v):
        return A*(v-(-b*v.log1p()).expm1())
    assert h(l)<1<h(r)
    for _ in range(780):
        mid = (l+r)/2
        if h(mid)<1:
            l = mid
        else:
            assert h(mid)>1
            r = mid
    tiny = R(2)**-300
    err = R('1e-44')
    assert residual(R(0).union(tiny),True)<err
    assert residual(l.union(r),True)<err,residual(l.union(r),True)
    n = 420
    nodes = [(R.pi()*(2*j+1)/(2*n)).cos() for j in range(n)]
    panels = 0
    worst = max(residual(l.union(r),True).upper(), residual(R(0).union(tiny),True).upper())
    def visit(a,d,depth=0):
        nonlocal worst,panels
        assert depth < 30
        mid, rad = (a+d)/2, (d-a)/2
        box = C(mid+R(0,1)*rad*5/4,R(0,1)*rad*3/4)
        assert (1+box).real > 0
        u,w2,m = data(box)
        rho = abs(w2).upper().sqrt()
        # Near zero factor v out of h, u and w to avoid interval dependency.
        regular = abs(w2)>0 and abs(u*u+w2)>0
        if abs(box)<R('0.01') and box.real>0:
            g = A*(1+b+C(R(0,0.02),R(0,0.02)))
            s2 = (A*(1+box))**2
            u1 = tip*(2+box)-(2*s2-1)*box*g*g/4
            w21 = s2*g*g*(s2-1)*(1-(box*g)**2)/4
            regular = abs(w21)>0 and abs(u1*u1+w21)>0
        if not (m.real>0 and (-u.real>rho or regular)):
            visit(a,mid,depth+1)
            visit(mid,d,depth+1)
            return
        radius = abs(tip+u).upper()+rho
        zmax = (abs(u).upper()+rho)/tip
        M = abs(m.log())
        for j in range(76):
            M += abs(c[j])*radius**j
        M += sum(abs(x)*zmax**(j*alpha+k) for x,(j,k) in zip(c[76:],pairs))
        tail = 8*M*R(2)**(-n)
        if not tail<err/10:
            visit(a,mid,depth+1)
            visit(mid,d,depth+1)
            return
        panels += 1
        if (panels-1)%stride != offset:
            return
        samples = [residual(mid+rad*t).upper() for t in nodes]
        assert all(v.is_finite() for v in samples)
        E = max(samples)
        total = ((3+R(n).log())*E+tail).upper()
        assert total<err, (mid.str(4),total.str(8))
        worst = max(worst,total)

    top = l
    while top>2*tiny:
        visit(top/2,top)
        top /= 2
    visit(tiny,top)
    return panels, int((worst*10**48).ceil().unique_fmpz())


def shard(args):
    i, offset, stride = args
    return certify(R(i), offset, stride)


def separation(units):
    # Arithmetic is rational here, independent of Arb endpoint rounding.
    def point(data):
        c = list(map(Q, data['coef']))
        return 1+Q(data['b']), c[0]+sum(c[76:])

    L,A = point(lo)
    U,B = point(hi)
    assert Q(4,3)<L<U<Q(7,5) and U-L == Q(1,10**40)
    assert A>0>B and (A-B)/(U-L)>Q(4,5)
    error = Q(units,10**48) + 10**32*(U-L)**2/8
    x = L+(U-L)*(A-error)/(A-B)
    y = L+(U-L)*(A+error)/(A-B)
    assert L<x<y<U
    a,b,c,d = 1,1,2,1
    while True:
        p,q = a+c,b+d
        if Q(p,q)<x:
            a,b = p,q
        elif Q(p,q)>y:
            c,d = p,q
        else:
            break
    assert b*c-a*d == 1 and L<Q(a,b)<x<=Q(p,q)<=y<Q(c,d)<U
    gap = min(x-Q(a,b), Q(c,d)-y)*(A-B)/(U-L)
    assert gap>Q(1,10**46)
    scale = 10**46
    print("C lower, upper in units of 10^-46", x*scale//1, -((-y*scale)//1))
    print("Farey neighbors", Q(a,b), Q(c,d))
    print("first admissible fraction", Q(p,q))
    print("smaller denominators have |log R| > 10^-46")


if __name__ == '__main__':
    from multiprocessing import Pool
    stride = 4
    with Pool(2*stride) as pool:
        results = pool.map(shard, [(i,j,stride) for i in range(2) for j in range(stride)])
    for i in range(2):
        part = results[i*stride:(i+1)*stride]
        assert len({n for n,_ in part}) == 1
        print(i, part[0][0], max(v for _,v in part), flush=True)
    assert max(v for _,v in results) <= 2800
    separation(2800)
