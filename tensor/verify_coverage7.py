"""Finite checks for 07_three_choices and absorb/six_primes. Python standard library."""
from fractions import Fraction as F
from math import gcd, factorial
from itertools import product
from collections import Counter
from cmath import exp, pi


def grids():
    rows = ((1,0,0,0),(1,0,1,-1),(1,1,0,-1),(0,1,0,0),(0,0,1,0),(0,0,0,1))
    center = (409,394,400,406)
    def vecsum(indices):
        return tuple(sum(rows[j][i] for j in indices) for i in range(4))
    def rank(m):
        a = [list(map(F,row)) for row in m]
        r = 0
        for j in range(4):
            t = next((i for i in range(r,len(a)) if a[i][j]),None)
            if t is None:
                continue
            a[r],a[t] = a[t],a[r]
            a[r] = [v/a[r][j] for v in a[r]]
            for i in range(r+1,len(a)):
                a[i] = [x-a[i][j]*y for x,y in zip(a[i],a[r])]
            r += 1
        return r
    ps = ((0,3,4),(1,3,5),(2,4,5))
    assert len({vecsum(j) for j in ps})==1
    for j in ps:
        assert rank([rows[i] for i in j])==3
        assert rank([rows[i] for i in range(6) if i not in j]+[vecsum(range(6))])==4
    for corner in product((-1,1),repeat=4):
        u = [F(c)+F(t,10) for c,t in zip(center,corner)]
        exps = [sum(x*y for x,y in zip(row,u)) for row in rows]
        assert all(380<v<420 for v in exps)
        assert 2300<sum(exps)<2550
        h = sum(exps[i] for i in ps[0])
        assert 1100<h<1300
    r=F(1001,1000)
    assert F(1,5)*F(9,10)**2/(F(102,100)*r**3)>F(15,100)
    assert F(21,100)*F(91,100)**2<F(18,100)
    assert F(21,100)*r**3<F(211,1000)
    assert F(905,1000)*r<F(91,100)
    assert F(1,5)*F(9,10)/(F(102,100)*r**6)>F(1,10)
    assert F(21,100)*F(91,100)*10<3
    print("Grid ranks 3 and 4, all 16 corners, real intervals OK")


def sieve_bounds():
    assert F(2*3090+3*1900,10000)-F(100355,100000)>F(12*15,1000)
    assert F(14,1000)-F(385,100000)>F(9,1000)
    assert F(68,100000)<F(1,1000)
    # e^8 < 3^8 and successive even terms have ratio at most 16/(33*34).
    tail=3**8*F(4**32,factorial(32))/(1-F(16,33*34))
    assert tail<F(1,2)
    assert F(1,4)+F(19,20)*F(7,8)==F(173,160)
    assert F(995,1000)+F(1,10)*F(49,100)==F(1044,1000)
    print("Sieve bound",float(tail),"and decay exponents OK")


def frequent():
    count = 0
    for k in (3,5,7,11):
        for d in range(1,16):
            for a in (17,19):
                if gcd(k,a*d)>1:
                    continue
                for s in range(1,12):
                    for j in range(s):
                        if gcd(j,s)>1:
                            continue
                        n0=(-2*pow(k,-1,d*a))%(d*a)
                        # Average over s successive terms of the progression.
                        avg=sum(exp(2j*pi*j*((n0+d*a*i)%s)/s) for i in range(s))/s
                        rhs=exp(2j*pi*j*((-2*pow(k,-1,s))%s)/s) if d%s==0 else 0
                        assert abs(avg-rhs)<1e-12
                        count+=1
    print("Projection identities",count,"OK")


def triangle():
    # Exhaust all three binary functions of two independent bits each.
    maps = list(product((0,1),repeat=4))
    count=0
    for f,g,h in product(maps,repeat=3):
        n=sum(f[2*u+v]*g[2*u+w]*h[2*v+w] for u,v,w in product(range(2),repeat=3))
        assert n*n<=sum(f)*sum(g)*sum(h)
        count+=1
    print("Shared-variable Cauchy inequality",count,"binary instances OK")


if __name__=="__main__":
    grids()
    sieve_bounds()
    frequent()
    triangle()
