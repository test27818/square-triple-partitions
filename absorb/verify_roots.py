"""Exact finite tests for the root-average and pad-removal review."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import gcd, prod


def primes(n):
    return [p for p in range(2,n+1) if n % p == 0 and
            all(p % d for d in range(2,p))]


def inv(x, m):
    return pow(x,-1,m)


def k4():
    count = 0
    for m in range(2,112):
        units = [i for i in range(m) if gcd(i,m)==1]
        data = Counter(((a+b)%m,(inv(a,m)+inv(b,m))%m)
                       for a in units for b in units)
        t = sum(v*v for v in data.values())
        tau3 = sum(m%(i*j)==0 for i in range(1,m+1)
                    for j in range(1,m//i+1))
        assert t <= 2*m*m*tau3
        for h in range(m):
            for k in range(m):
                stabilizer = [s for s in units if (s-1)*h%m == 0 and (s-1)*k%m == 0]
                assert stabilizer == [s for s in units if (s-1)%(m//gcd(m,h,k))==0]
                count += 1
    print("Fourth-moment moduli", 110, "stabilizers", count)


def crt_graph():
    count, freq = 0, 0
    for S in [1,2,3,5,6,10,15,30]:
        for u in [2,3,4,5,6,7,9,10,12,15,18,25]:
            m = u*S
            S1 = gcd(S,u)
            S2 = S//S1
            m1 = u*S1
            gamma, delta = inv(S2,m1), inv(m1,S2)
            target = u * prod(F(p-1,p) for p in primes(u) if S%p)
            for sign in (1,-1):
                # ud-cv=sign. Test fixed first coordinate with both signs.
                rows = {}
                for c in range(m):
                    if gcd(c,u)>1:
                        continue
                    v0 = (-sign*inv(c,u))%u
                    for v in range(v0,m,u):
                        d = (c*v+sign)//u
                        rows.setdefault((c%S,v%S,d%S), []).append((c,v))
                assert len(rows)==sum((u*d-c*v-sign)%S==0
                                      for c,v,d in product(range(S),repeat=3))
                for key, pairs in rows.items():
                    assert len(pairs)==target
                    count += 1
                for key in list(rows)[::max(1,len(rows)//4)]:
                    c0,v0,d0 = key
                    a = u*d0-sign
                    assert gcd(a,m1)==1
                    for h,k in [(0,0),(1,0),(0,-1),(2,4),(3,-6),(-7,5)]:
                        direct = Counter((h*c+k*v)%m for c,v in rows[key])
                        predicted = Counter()
                        for y in range(m1):
                            if gcd(y,m1)>1 or (y-c0)%S1:
                                continue
                            z = a*inv(y,m1)%m1
                            e = gamma*S2*(h*y+k*z) + delta*m1*(h*c0+k*v0)
                            predicted[e%m] += 1
                        assert direct == predicted
                        for j in range(S1):
                            assert gcd(gamma*h+j*u,gamma*k*a,m1)<=S1*gcd(h,k,u)
                        freq += 1
    print("Fixed-column counts", count, "CRT Fourier-residue multisets", freq)


def lines():
    count = 0
    for S in [2,3,5,6,10,15,30]:
        ps = primes(S)
        rows = Counter()
        for u,c,v,d in product(range(S),repeat=4):
            if (u*d-v*c-1)%S:
                continue
            labels = tuple((-c*inv(u,p))%p if u%p else p for p in ps)
            rows[labels] += 1
            count += 1
        assert len(rows)==prod(p+1 for p in ps)
        assert len(set(rows.values()))==1
        assert sum(rows.values())==S**3 * prod(F(p*p-1,p*p) for p in ps)
    print("Special-linear matrices with joint uniform line tuples", count)


def completion(u,v):
    c = -inv(v,u)%u
    d = (1+v*c)//u
    assert u*d-v*c==1
    return c,d


def transported():
    count = 0
    for u,v in product(range(2,50),repeat=2):
        if gcd(u,v)!=1:
            continue
        c,d = completion(u,v)
        r = F(c,u)
        assert F(d,v)-r==F(1,u*v)
        for i,j in product(range(1,8),range(-5,6)):
            if gcd(i,j)!=1:
                continue
            p,t = completion(i,j)
            x,y = u*i+c*j,v*i+d*j
            if x<=0 or y<=0:
                continue
            assert gcd(x,y)==1
            assert F(x,u)==i+r*j and F(y)==v*(i+r*j)+F(j,u)
            assert ((p+r*t)/(i+r*j))%1==F(completion(x,y)[0],x)
            count += 1
    print("Transported completion ratios", count)


def shift():
    A,B,D,m,r = 3,5,7,11,13
    good,bad = 0,0
    for a in (2,-2):
        for h in range(1,5001):
            if (A*h+a)%m or (B*h+a)%r:
                continue
            n,s = (A*h+a)//m, (B*h+a)//r
            if n<=0 or s<=0:
                continue
            assert B*m*n-A*r*s==a*(B-A)
            assert gcd(A,n)==gcd(B,s)==1
            primitive = gcd(D*B*m,s)==gcd(D*A*r,n)==1
            assert primitive == (gcd(D,n*s)==1)
            good += int(primitive)
            bad += int(not primitive)
    assert good and bad
    print("Signed lifts", good, "primitive and", bad, "eliminated by pad collision")


def pads():
    groups = [[3,5,7,11,13],[17,19,23,29,31]]
    V = [sum(F(1,p) for p in group) for group in groups]
    J = 2
    u = direct = allowed = mass = F(0)
    for arrays in product(*[list(product(group,repeat=J)) for group in groups]):
        D = prod(prod(group) for group in arrays)
        P = prod(v**(-J) for v in V)/D
        u += P
        ok = all(len(set(a))==J and not (set(a)&set(g[:2]))
                 for g,a in zip(groups,arrays))
        if ok:
            allowed += P
            direct += prod(v**(-J-2) for v in V)/D
            mass += 1
    assert u==1 and direct==allowed*prod(v**-2 for v in V) and mass==36
    print("Ordered pads", 625, "with valid tuples", int(mass))


def exponents():
    assert F(50,100)+F(21,100)==F(71,100)
    assert F(76,100)+F(20,100)==F(96,100)<F(98,100)
    assert 1-3*F(1,8)==F(5,8)
    assert 11*F(1,100)-9*F(2,100)==-F(7,100)
    print("Exponent margins OK")


if __name__=="__main__":
    k4()
    crt_graph()
    lines()
    transported()
    shift()
    pads()
    exponents()
    print("Exact finite checks passed.")
