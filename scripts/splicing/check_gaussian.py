"""Exact integer interval bounds for the large-row variance estimate."""

from math import isqrt
from fractions import Fraction as F

SCALE = 10**10


class I:
    """Closed interval [lo/SCALE, hi/SCALE]."""

    def __init__(self, lo, hi):
        assert lo <= hi
        self.lo, self.hi = lo, hi

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __add__(self, y):
        if isinstance(y, int):
            y = point(y)
        return I(self.lo + y.lo, self.hi + y.hi)

    __radd__ = __add__

    def __sub__(self, y):
        return self + (-y)

    def __rsub__(self, y):
        return (-self) + y

    def __mul__(self, y):
        if isinstance(y, int):
            y = point(y)
        s = (self.lo * y.lo, self.lo * y.hi, self.hi * y.lo, self.hi * y.hi)
        return I(min(s) // SCALE, -(-max(s) // SCALE))

    __rmul__ = __mul__

    def __truediv__(self, y):
        if isinstance(y, int):
            y = point(y)
        assert y.lo > 0
        return self * I(SCALE**2 // y.hi, -(-SCALE**2 // y.lo))

    def __rtruediv__(self, x):
        return point(x) / self

    def sqrt(self):
        assert self.lo >= 0
        return I(isqrt(self.lo * SCALE), isqrt(self.hi * SCALE) + 1)

    def sq(self):
        low = 0 if self.lo <= 0 <= self.hi else min(self.lo**2, self.hi**2)
        return I(low // SCALE, -(-max(self.lo**2, self.hi**2) // SCALE))


def point(n):
    return I(n * SCALE, n * SCALE)


def box(i, j, n):
    assert SCALE % n == 0
    return I(i * (SCALE // n), j * (SCALE // n))


def power_floor(x, p, q):
    """Floor of SCALE*(x/SCALE)**(p/q), for 0<x<SCALE."""
    assert 0 < x < SCALE and 0 < p < q
    target = x**p * SCALE**(q-p)
    lo, hi = 0, SCALE
    while hi > lo + 1:
        mid = (lo + hi) // 2
        if mid**q <= target:
            lo = mid
        else:
            hi = mid
    return lo


def chart(a):
    # 23/84 <= b/(1+b) <= 17/62
    r = I(power_floor(a.lo, 17, 62), power_floor(a.hi, 23, 84) + 1)
    S = r / a
    y = S * (1-a)
    x = (1 + r.sq() - y.sq()) / 2
    return r, y, S, x


def geometry():
    b = box(3773, 3777, 10000)
    eta = 1 - 1 / (1+b)
    assert eta.lo * 84 > 23 * SCALE and eta.hi * 62 < 17 * SCALE
    r, y, _, _ = chart(box(294, 294, 1000))
    assert (y-r).lo > SCALE
    r, y, _, _ = chart(box(295, 295, 1000))
    assert (y-r).hi < SCALE
    n = 20000
    mx = [0]*6
    filtered = [0]*6
    for i in range(294*n//1000, n//2):
        a = box(i, i+1, n)
        r, y, S, x = chart(a)
        assert 70*SCALE < 100*min(r.lo,y.lo) and 100*max(r.hi,y.hi) < 173*SCALE
        if 100*i >= 49*n:
            assert 82*SCALE < 100*r.lo and 100*r.hi < 83*SCALE and 100*y.hi < 87*SCALE
        c = b*r.sq() / (S*(y+b*r))
        D2 = r.sq() - 2*c*x
        invD = (D2+c.sq()).sqrt()/D2
        rp = eta*r/a
        yp = -y*((1-eta)/a + 1/(1-a))
        jac = r*y*(rp.sq()+yp.sq()-(r.sq()+y.sq()-1)*rp*yp/(r*y)).sqrt()
        # Lower bound for (Im w)^2/(a-a_min)
        gap = S*(2+(1-eta)*(1-2*a)/a)
        I2_scaled = (S.sq()-1)*(1+y-r)*gap/4
        if 10*i < 3*n:
            I2 = I2_scaled
            idx = 0
        else:
            I2 = (S.sq()-1)*(1-(y-r).sq())/4
            idx = 2 if 20*i < 7*n else 4
        weight = jac*(1+invD)/(2*box(314159,314160,100000)*y.sq()*S.sq()*S*S.sqrt())
        f0 = weight/I2.sqrt()
        f1 = f0/(S*r).sq()
        mx[idx] = max(mx[idx], f0.hi)
        mx[idx+1] = max(mx[idx+1], f1.hi)
        # At D=7/2 with multiplier 1-2s/5.
        re_s = x+r.sq()-2*x.sq()
        filt = S.sqrt()*(1-4*re_s/5+4*(r*y).sq()/25)
        if 20*i < 7*n:
            g0 = weight*filt/I2_scaled.sqrt()
            g1 = g0/(S*r).sq()
            filtered[0] = max(filtered[0], g0.hi)
            filtered[1] = max(filtered[1], g1.hi)
        if 10*i >= 3*n:
            filtered[2] = max(filtered[2], (f0*filt).hi)
            filtered[3] = max(filtered[3], (f1*filt).hi)
        if 20*i >= 7*n:
            filtered[4] = max(filtered[4], (f0*filt).hi)
            filtered[5] = max(filtered[5], (f1*filt).hi)
    print("Filtered geometry ceilings in units of 10^-10", filtered)
    assert all(x*1000 < SCALE*t for x,t in zip(filtered,[42,14,540,182,210,110]))
    print("Geometry ceilings in units of 10^-10",mx)
    assert all(x*10000 < SCALE*t for x,t in zip(mx,[135,45,1750,590,3000,1600]))


def local():
    n = 1000
    mx = [0,0]
    for i in range(294*n//1000,n//2):
        a = box(i, i+1,n)
        r,y,S,x = chart(a)
        y2 = y.sq()
        imag2 = r.sq()-x.sq()
        for j in range(-n//20,n//20):
            d = box(j,j+1,n)
            z = a+d
            prev = z-box(0,2,10000)
            beta = a.sq()*(2-a-prev)/(a+(1-2*a)*prev)
            e = ((1-z)/(1-a)).sq()
            t = (z/a).sq()
            real = (1-2*x)*e + beta*t + (2*x.sq()-r.sq())*(e-t)
            imag_coeff = 2*x*(e-t)-2*e
            g2 = (real.sq()+imag_coeff.sq()*imag2)/y2
            u = 1000*d.sq()
            denom = 1+u+u.sq()/2
            v0 = 2*point(5001)/5000*a*(1-a)/(z*(1-z))/denom
            v1 = v0*g2
            mx[0] = max(mx[0],v0.hi)
            mx[1] = max(mx[1],v1.hi)
    print("Gaussian ceilings in units of 10^-10", mx)
    assert mx[0]*100 < 210*SCALE and mx[1]*100 < 610*SCALE


def scalar_bounds():
    def exp_neg_upper(t):
        assert t > 0
        s = term = F(1)
        for i in range(1, 101):
            term = term*t/i
            s += term
        return 1/s

    def root_upper(x):
        return F(1 + isqrt(10**24 * x.numerator // x.denominator), 10**12)

    k = 5000
    T = F(19, 5)*k
    pi_hi = F(22, 7)
    B = root_upper(F("2.1")) * (1 + F(5,49))**2 * (F(".83") + (1 + F(".87")**2)/F(".82"))
    assert B < 6
    assert (F("1.73")+(1+F("1.73")**2)/F(".70"))/F(".294")**2 < 90
    crude = 8100*pi_hi*(k+1)
    assert crude*exp_neg_upper(F(".01")*k) < F("3e-14")
    assert 3*crude*exp_neg_upper(F(".104")*k) < F("1e-12")
    assert F(".30")*(F("6.11")+36+18)/(4*F("2.6")*k) < F(".00035")
    for vals in (("2.1",".0135",".175",".30"), ("6.1",".0045",".059",".16")):
        C, low, mid, high = map(F, vals)
        assert 2*low*root_upper(F(".006")) + F(".05")*mid + F(".15")*high < F(".1")
        u = 2*low*root_upper(F(".006"))*exp_neg_upper(T*F(".024")**2)
        assert C*(u+high*root_upper(pi_hi/T)) < F(".01256")
        v = 2*root_upper(F(2))*low*root_upper(root_upper(1/T))
        w = F(".15")*high*exp_neg_upper(T*F(".026")**2)
        assert C*(v+mid*root_upper(pi_hi/T)+w) < F(".01156")
    assert F(".01256")+F(".00035")+F("2e-12") < F(".013")
    lam = F("38.38")
    assert F(".999")**2/(2*F(".013")) > lam
    assert 12*(k+4*k*k/(lam-7))*exp_neg_upper(lam) < F("1e-9")
    # Filtered D=7/2 estimates.
    assert 16*pi_hi < F("2.67")**4
    assert F(".21")*(F("6.11")+36+18)/(4*F("2.6")*k) < F(".00025")
    for vals in (("2.1",".042",".54",".21"), ("6.1",".014",".182",".11")):
        C, low, mid, high = map(F, vals)
        assert 2*low*root_upper(F(".056")) + F(".15")*high < F(".1")
        u = 2*low*root_upper(F(".006"))*exp_neg_upper(T*F(".025")**2)
        assert C*(u+mid*root_upper(pi_hi/T)) < F(".0146")
        v = F("2.67")*low*root_upper(root_upper(1/T))
        w = F(".15")*high*exp_neg_upper(T*F(".025")**2)
        assert C*(v+w) < F(".0201")
    assert F(".0201")+F(".00025")+F("2e-12") < F(".0204")
    lam = F("24.46")
    assert F(".999")**2/(2*F(".0204")) > lam
    assert 12*(k+4*k*k/(lam-7))*exp_neg_upper(lam) < F(".002")
    print("Scalar checks passed")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O to enable interval checks")
    geometry()
    local()
    scalar_bounds()
