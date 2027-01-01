"""Validated boundary correction. Requires the endpoint bounds from radius.py."""
from radius import lo, hi, pairs, R, C, Q, ctx
from flint import acb_poly
from functools import lru_cache

ctx.prec = 960
D = 320


@lru_cache(None)
def rule(n):
    return [R.legendre_p_root(n, k, weight=True) for k in range(n)]


def run(task):
    endpoint, offset, stride, alternate = task
    data = [lo, hi][endpoint]
    b = R(data['b'])
    c = list(map(R, data['coef']))
    A = R(2)**(1/(1+b))
    tip = A*A/4
    alpha = R.pi()/(2*(R.pi()-((1+b)*(A*A-1).sqrt()).atan()))
    assert R('.7') < alpha < R('.8')
    assert max(map(abs,c)) < R('1e44')
    P = acb_poly(c[:76])
    Pd = P.derivative()
    group = []
    for j in range(1,13):
        row = [(k,a) for (i,k),a in zip(pairs,c[76:]) if i==j]
        assert [k for k,a in row] == list(range(len(row)))
        group.append((acb_poly([a for k,a in row]),
                      acb_poly([a*(k+j*alpha) for k,a in row])))
    assert len(c) == 154 and len(pairs)==78 and max(map(max,pairs)) <= 12

    def h(v):
        return A*(v-(-b*v.log1p()).expm1())

    a,d = R(0),R(1)
    for _ in range(880):
        m = (a+d)/2
        if h(m)<1:
            a = m
        else:
            assert h(m)>1
            d = m
    V = a.union(d)
    assert R('.4')<V<R('.6') and h(a)<1<h(d)
    def geometry(x):
        v = V*x
        S = A*(1+v)
        g = h(v)
        g2 = g*g
        s2 = S*S
        u = tip*v*(2+v)-(2*s2-1)*g2/4
        w2 = s2*g2*(s2-1)*(1-g2)/4
        return v,S,g,u,w2

    def value(x):
        v,S,g,u,w2 = geometry(x)
        w = w2.sqrt()
        s = C(tip+u,w)
        z = C(-u,-w)/tip
        r = (alpha*z.log()).exp()
        B = C(0)
        E = C(0)
        for p,q in reversed(group):
            B = r*(B+p(z))
            E = r*(E+q(z))
        F = ((S*S-g*g)/4).log()-(P(s)+B).real
        gp = A*V*(1+b*((-b-1)*v.log1p()).exp())
        up = (S*A*V*(1-2*g*g)-(2*S*S-1)*g*gp)/2
        wp = w*(A*V/S+gp/g+S*A*V/(S*S-1)-g*gp/(1-g*g))
        ds = C(up,wp)
        deriv = (1/s-Pd(s)+E/(tip*z))*ds
        if alternate:
            return F*(ds/s).imag + (P(s)+B).imag*deriv.real
        return F*deriv.imag

    # Bound H' on the two omitted real tails.
    tiny = R(2)**(-D)
    assert abs(Pd(C(tip)+C(R(0,100*tiny),R(0,100*tiny)))) < 100
    assert abs(c[76])<2
    v,S,g,u,w2 = geometry(R(1).union(1-tiny))
    w = w2.nonnegative_part().sqrt()
    s,z = C(tip+u,w),C(-u,-w)/tip
    r = (alpha*z.log()).exp()
    E = C(0)
    for p,q in reversed(group):
        E = r*(E+q(z))
    assert abs(Pd(s)-E/(tip*z))<100

    total = R(0)
    count = 0
    def panel(side, left, right, depth=0):
        nonlocal count,total
        assert depth<24
        mid,rad = (left+right)/2,(right-left)/2
        # Bernstein ellipse 4 inside ellipse 5. Use Cauchy for the derivative.
        box = C(mid+R(0,1)*rad*R('2.6'),R(0,1)*rad*R('2.4'))
        x = box if side==0 else 1-box
        v,S,g,u,w2 = geometry(x)
        m = (S*S-g*g)/4
        regular = abs(w2)>0 and abs(u*u+w2)>0
        if abs(box)<R('0.001') and box.real>0:
            if side==0:
                G = A*V*(1+b+C(R(0,.01),R(0,.01)))
                U = tip*V*(2+v)-(2*S*S-1)*x*G*G/4
                W = S*S*G*G*(S*S-1)*(1-g*g)/4
                regular = abs(W)>0 and abs(U*U+W)>0
            else:
                regular = abs(u*u+w2)>0 and abs(g)>0 and abs(1+g)>0 and abs(S*S-1)>0
        rho = abs(w2).upper().sqrt()
        if not (regular and (1+v).real>0 and m.real>R('.1') and
                abs(m)<5 and abs(tip+u)+rho<3 and (abs(u)+rho)/tip<6):
            panel(side,left,mid,depth+1)
            panel(side,mid,right,depth+1)
            return
        count += 1
        if (count-1)%stride!=offset:
            return
        integral = R(0)
        for node,weight in rule(279 if alternate else 265):
            t = mid+rad*node
            integral += weight*value(t if side==0 else 1-t)
        total += rad*integral
        assert total.is_finite()
    for side in range(2):
        for k in range(2,D+1):
            panel(side,R(2)**(-k),R(2)**(1-k))
    return count, total.str(110)


def integrate(alternate=False):
    from multiprocessing import Pool
    stride = 4
    with Pool(8) as pool:
        results = pool.map(run,[(i,j,stride,alternate) for i in range(2) for j in range(stride)])
    values = []
    for i in range(2):
        part = results[i*stride:(i+1)*stride]
        assert {n for n,_ in part} == {765}
        v = sum(R(x) for n,x in part)/R.pi()
        assert v.is_finite() and v.rad()<R('1e-100')
        print("endpoint",i,"correction",v.str(48),flush=True)
        values.append(v)
    return values


def separate(values):
    def corrected(data, v):
        c = list(map(Q,data['coef']))
        n = int((v*10**90).floor().unique_fmpz())
        return 1+Q(data['b']), c[0]+sum(c[76:])+Q(n,10**90)

    L,A = corrected(lo,values[0])
    U,B = corrected(hi,values[1])
    assert U-L == Q(1,10**40) and A>0>B
    err = Q(40,10**80)
    x = L+(U-L)*(A-err)/(A-B)
    y = L+(U-L)*(A+err)/(A-B)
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
    assert min(x-Q(a,b),Q(c,d)-y)*(A-B)/(U-L)>Q(1,10**79)
    assert q == 1550485147719164629708176035971893907651
    unit = 10**80
    l,r = x*unit//1,-((-y*unit)//1)
    assert Q(a,b)<Q(l,unit) and Q(r,unit)<Q(c,d)
    assert ((x+y)/2).limit_denominator(q)==Q(p,q)
    print("C bounds in units of 10^-80",l,r)
    print("neighbors",Q(a,b),Q(c,d))
    print("minimum denominator witness",Q(p,q))
    print("smaller denominators have |log R| > 10^-79")


if __name__=='__main__':
    import sys
    main = integrate()
    if '--audit' in sys.argv:
        check = integrate(True)
        assert all(abs(x-y)<R('1e-90') for x,y in zip(main,check))
        print("integration by parts cross-check passed")
    separate(main)
