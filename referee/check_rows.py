"""Independent checks on the weights and congruences in triangle_rows.md."""
from fractions import Fraction as F
from math import gcd, isqrt, sqrt, prod
from collections import Counter
from itertools import product
from functools import lru_cache
import sys

names='OLH'
U=((F(5,4),F(1,2),F(1)),(F(1,2),F(1,2),F(1)),(F(1),F(1),F(0)))
K=((F(5,8),F(1,8),F(1,4)),(F(1,4),F(1,4),F(1,2)),(F(1,2),F(1,2),F(0)))


def typ(a):
    return 0 if a%2 else (1 if a%4 else 2)


def small():
    for exponent in range(2,8):
        m=2**exponent
        for shift in (2,-2):
            tot=Counter()
            for b,d,t in product(range(m),repeat=3):
                # Sum over x via the classical unit/nonunit congruence.
                g=gcd(t,m)
                if (b*d-shift)%g:
                    continue
                h=m//g
                x0=((b*d-shift)//g)*pow(t//g,-1,h)%h if h>1 else 0
                for x in range(x0,m,h):
                    tot[x,typ(b)]+=1
            for x in range(m):
                assert tuple(F(tot[x,j],m*m)*U[typ(x)][j] for j in range(3))==K[typ(x)]
    print("2-adic rows: exact for 2^2 through 2^7, both signs")
    for p,e in ((3,1),(3,2),(3,3),(5,2),(7,2),(11,1)):
        m=p**e
        for shift in (2,-2):
            for x in range(m):
                g=gcd(m,x)
                only1=other=0
                for b,d in product(range(m),repeat=2):
                    if (b*d-shift)%g:
                        continue
                    if x*b%p==0:
                        only1+=g
                    else:
                        other+=g
                assert only1*F(p,p-1)+other*F(p*(p-2),(p-1)**2)==m*m
    print("Odd prime powers: six exact tests for every root and both signs")
    cases=0
    for x in range(1,65):
        for r in (1,3,5,7,9,11,15,105):
            for e in (0,1,2):
                q=r*2**e
                G=gcd(q,x)
                for s in (-1,1):
                    for d in range(1,65):
                        direct=[v for v in range(x) if (q*v*d-2*s)%x==0]
                        if 2%G:
                            assert not direct
                            continue
                        m=x//G
                        h=gcd(m,d)
                        if (2//G)%h:
                            assert not direct
                            continue
                        M=m//h
                        lhs=q//G*(d//h)
                        v0=(2*s//(G*h))*pow(lhs,-1,M)%M if M>1 else 0
                        assert direct==list(range(v0,x,M))
                        cases+=1
    print("Divisibility reduction for solvable fibres:",cases)


def primes(n):
    a=bytearray(b'\1')*(n+1)
    a[:2]=b'\0\0'
    for p in range(2,isqrt(n)+1):
        if a[p]:
            a[p*p::p]=b'\0'*((n-p*p)//p+1)
    return [i for i,v in enumerate(a) if v]


def scan(X,roots):
    ps=primes(max(100000,isqrt(X)+1))
    const=prod(p*(p-2)/(p-1)**2 for p in ps if p>2)
    n=X-X//100
    @lru_cache(maxsize=80000)
    def factors(v):
        a=1.
        r=1.
        for p in ps:
            if p*p>v:
                break
            if v%p==0:
                if p>2:
                    a*=(p-1)/(p-2)
                r*=p/(p-1)
                while v%p==0:
                    v//=p
        if v>1:
            if v>2:
                a*=(v-1)/(v-2)
            r*=v/(v-1)
        return a,r
    def edge(x,b,d,t,s):
        assert b*d-x*t==2*s
        a=d*t
        assert min(x,b,a)>X//100 and max(x,b,a)<=X
        assert len({x,b,a})==3
        assert x*a*b+1==(x*t+s)**2
    print("X",X,"Euler product cut at",ps[-1])
    print("x class   mass       O        L        H    E[b/phi]  triangles")
    for x in roots:
        assert X//100<x<=X
        weight=const*factors(x)[0]*sqrt(x)/(n*n)
        counts=[0.]*3
        tri=0
        moment=0.
        for d in range(1,isqrt(100*x)+4):
            g=gcd(x,d)
            if 2%g:
                continue
            M=x//g
            u=2//g*pow(d//g,-1,M)%M
            for s in (1,-1):
                start=X//100+1
                lo=start+(s*u-start)%M
                for b in range(lo,X+1,M):
                    t=(b*d-2*s)//x
                    a=d*t
                    if a<=X//100 or a>X:
                        continue
                    edge(x,b,d,t,s)
                    i,j=typ(x),typ(b)
                    f,r=factors(b)
                    mu=weight*sqrt(a*b)*float(U[i][j])*f
                    assert U[i][j]==U[j][i] and mu>0
                    counts[j]+=mu
                    moment+=mu*r
                    if (x+b)%2 or not X<=50*a<=2*X:
                        continue
                    if not (x<=b<=2*x if 2*x<=X else x<=2*b<=2*x):
                        continue
                    w=(x+b)//2
                    edge(x,w,2*d,t+d,s)
                    edge(b,w,2*t,t+d,-s)
                    tri+=1
        print("%d %s "%(x,names[typ(x)]),*(f"{v:.6f}" for v in (sum(counts),*counts,moment/sum(counts))),tri)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('No -O please')
    small()
    if '--large' in sys.argv:
        scan(100000000,[1000001, 5412357, 9699690, 16777216, 43648605, 48498450, 58198140, 99999989, 100000000])
