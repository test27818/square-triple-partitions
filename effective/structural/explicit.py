"""Small exact checks and decimal threshold calculator for manuscripts 10, 11.

Default --x-power=1737, --eta-power=31 illustrates only the cost of gluing.
Given X_* <= 10**u, eta >= 10**(-v), use --x-power u --eta-power v.
The program handles the *exponents*, without materializing those powers.
"""
import argparse
from fractions import Fraction as F
from functools import lru_cache
from math import comb, factorial, isqrt


def ceil(x):
    return -(-x.numerator // x.denominator)


@lru_cache(None)
def series(x):
    assert 1 <= x <= 2
    z = (x-1)/(x+1)
    assert isinstance(z, F)
    lo = 2*sum(z**(2*i+1) / (2*i+1) for i in range(18))
    return lo, lo+2*z**37/(37*(1-z*z))


@lru_cache(None)
def log_bounds(x):
    x = F(x)
    assert x > 0
    if x < 1:
        lo, hi = log_bounds(1/x)
        return -hi, -lo
    k = x.numerator.bit_length() - x.denominator.bit_length()
    if (1 << k) > x:
        k -= 1
    a, b = series(F(2))
    c, d = series(x / (1 << k))
    m = 10**12
    return F(int(m*(k*a+c)),m), F(ceil(m*(k*b+d)),m)


def lo(x):
    return log_bounds(x)[0]


def hi(x):
    return log_bounds(x)[1]


def verify():
    L = 4000
    primes = [n for n in range(2, 6300)
              if all(n % p for p in range(2, isqrt(n)+1))]
    from math import prod
    assert lo(prod(primes[:561])) > 4000
    assert lo(prod(primes[:796])) > 6001
    c4 = c5 = F(1)
    for p in primes:
        if p > 100:
            break
        t = F(1,p)
        e4 = (1+11*t+11*t*t+t**3)/(1-t)**5
        e5 = (1+26*t+66*t*t+26*t**3+t**4)/(1-t)**6
        c4 *= (1+4*t+(e4-1-16*t)/2)*(1-t)**4
        c5 *= (1+3*t+(e5-1-32*t)/5)*(1-t)**3
    assert c4 < 500 and hi(c4) + F(45,100) < 7
    assert c5 < 18000 and hi(c5) + F(55,100) < 11
    t = F(1,100)
    assert ((1+11*t+11*t*t+t**3)/(1-t)**5-1-16*t)/2 <= 45*t*t
    assert ((1+26*t+66*t*t+26*t**3+t**4)/(1-t)**6-1-32*t)/5 <= 55*t*t
    for k in range(6):
        assert 4*comb(4*k, k) >= 8**k
        assert 8*comb(5*k, k)*3**k >= 32**k
    # For k>=5 the consecutive ratios are products of increasing factors.
    for j in (4,5):
        k = 5
        assert comb(j*(k+1), k+1)*(j-2) >= 2**j * comb(j*k,k)
    log_degree = (F(L,1000)+562*hi(2)+hi(128*24)
                  +3*hi(1+2*L/lo(2))+7+4*hi(F(8,5)*L))
    log_pair = -F(499,1000)*L+798*hi(2)
    assert log_degree <= F(120,1000)*L
    assert log_pair <= -F(36,100)*L
    assert 1+F(5,2000)+hi(1+F(L,2)) < lo(F(8,5)*L)
    assert F(99**2,4*432) > F(56,10)
    log_p = hi(1000)+F(3,2)*hi(L)-F(18,100)*L+6*hi(10**4*L)
    assert log_p <= -F(148,1000)*L
    assert log_p+hi(20000*L) <= -F(144,1000)*L
    assert F(144,1000)*lo(100) > hi(F(18,10))
    assert F(18,1000)*56 >= 1
    assert hi(20) < F(4,1000)*L
    assert hi(360*L**2) < F(34,100)*L
    assert hi(8) < F(2,1000)*L
    assert hi(7*F(6,5)*640*6**4*3*2**3)+11 < 35
    assert 12*71*10 < 10**4 and 6*1801 < 20000
    h = 22
    gap = F(4,5)*(F(factorial(h-1), (2*h)**h))**2 / 4**h
    assert lo(gap) > -110
    assert factorial(h-1)*F(85,100*h)**h/lo(2) < F(1,4)
    hlow = F(79,50)*L+10*lo(10)
    hhigh = F(79,50)*L+24
    tpos = hhigh/21+hi(2)
    mpos = 113+hi(hhigh)
    assert hlow > 420*hi(2)
    assert hlow/462 > hi(2200)
    assert 2*mpos - hlow/21 < -55
    assert hi(10**7)+2*hhigh+4*tpos <= F(7,2)*L
    assert hi(10**5)+mpos+2*tpos <= F(19,100)*L
    assert 25+mpos+hi(10**4)+36+8*hi(L) - F(29,50)*L < -F(495,1000)*L
    assert hi(40)+F(14,100)*17 < F(5,1000)*L
    assert 2*(2*3*10**5*20*500+1501) < 7*10**10
    assert hi(7*10**10)<25
    assert hi(10**12) < 55
    print("10, 11: all listed rational checks passed")


def threshold(u, v):
    assert u >= 0 and v >= 0
    Mexp = max(F(u), F(4000)/lo(10), F(56*max(1,v)))
    nlog = F(7,2)*(hi(101)/lo(10)+Mexp)-lo(3)/hi(10)
    return ceil(nlog)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--x-power', type=int, default=1737)
    parser.add_argument('--eta-power', type=int, default=31)
    args = parser.parse_args()
    verify()
    print('Conditional on (H), X_* <= 10^%d, eta >= 10^(-%d), 0<eps<=0.001:'
          % (args.x_power, args.eta_power))
    print('sufficient n >= 10^%d' % threshold(args.x_power, args.eta_power))
