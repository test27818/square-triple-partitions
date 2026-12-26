"""Run with Python 3. No dependencies. Assertions use integers and fractions."""
from collections import Counter
from fractions import Fraction as F
from itertools import permutations, product
from math import gcd


def check_lifts():
    count = 0
    for x, k in product(range(1, 401), range(1, 151)):
        z, m = k*k*x+2*k, k*x+1
        P, Q = k*(k+1)*x+2*k+1, 4*m*(m+x)
        assert x < z < P < Q and z % k == 0 and (P-1) % k == 0
        assert P == z+z//k-1 and P % 2 == 1 and Q % 4 == 0
        for v, r in ((x, 2*m*(m+x)-1), (z, 2*m*P-1)):
            assert r*r == v*P*Q+1
            assert sum((r-1) % t == 0 or (r+1) % t == 0 for t in (v,P,Q)) >= 2
        count += 1
    print("Lifts:", count)


def check_two():
    # 0,1,2 mean odd, 2 mod 4, 0 mod 4.
    probs = {(0,0):12, (1,1):12, (1,2):5, (2,1):2, (3,0):1}
    joint = Counter()
    for (b,c), w in probs.items():
        cats = set(permutations([1]*b+[2]*c+[0]*(3-b-c)))
        for h in cats:
            good = []
            for s in product((1,-1),repeat=3):
                if abs(sum(s)) == 3:
                    continue
                vals = sorted(sum(u for u,t in zip(h,s) if t == j) for j in (1,-1))
                if vals == [0,0] or (vals[0] == 1 and vals[1] >= 2):
                    good.append(s)
            for s in good:
                joint[h[0],s[0],h[1],s[1]] += F(w,32*len(cats)*len(good))
    for a in range(3):
        for u in (1,-1):
            assert sum(joint[a,u,b,v] for b in range(3) for v in (1,-1)) == F(2 if a==0 else 1,8)
    for parity,goal in enumerate(([[18,3,3],[6,5,13],[6,13,5]],
                                  [[-6,0,0],[0,-3,-11],[0,-11,5]])):
        obtained = [[sum(joint[a,1,b,v]*v**parity for v in (1,-1))*24*8/(2 if a==0 else 1)
                     for b in range(3)] for a in range(3)]
        assert goal == obtained
    print("2-adic blocks: exact match")


def check_support():
    seen = 0
    for D in (4,8,12,16,20,24,28,36,40):
        # Units on either row vary freely, so normalize the bottom row product
        # by absorbing units except for one unit on each row. Solve for feasibility.
        units = tuple(p for p in range(D) if gcd(p,D)==1)
        images = [set(t*p % D for p in units) for t in range(D)]
        # Up to column permutation and simultaneous flip/sign change, x1,x2 on top.
        for x,y,z in product(range(D), repeat=3):
            actual = any((t-2) % D in images[z] for t in images[x*y % D])
            a,b = x*y,z
            two = (a*b % 2 == 1) or sorted((gcd(4,a),gcd(4,b))) == [2,4]
            odd = gcd(a,b,D//(D & -D)) == 1
            assert actual == (two and odd), (D,x,y,z)
            seen += 1
    print("Local support cases:", seen)


def check_special():
    # Deliberately bias p2 to a half-set of units or to a near-extremal subset.
    max_density = F(0)
    for L,ell in ((3,3),(5,5),(9,3),(25,5),(27,3),(49,7),(121,11)):
        units = [p for p in range(L) if p%ell]
        for pool in (units,units[:len(units)//2],units[::2]):
            # p1,p3 may be fixed to 1 here since both act by permutations.
            # Simultaneous variation of sign acts by permutation too.
            count3 = Counter()
            for x1 in range(L):
                cnt = Counter((2+x1*x2)*pow(p,-1,L)%L for p in pool for x2 in range(L))
                assert max(cnt.values()) <= 3*len(pool)
                if x1%ell:
                    assert min(cnt[x] for x in range(L)) == len(pool)
                count3.update(cnt)
                max_density = max(max_density, F(max(cnt.values()),len(pool)))
            assert all(abs(F(count3[x],L*len(pool))-1) <= F(2,ell) for x in range(L))
    print("Special-prime pair density maximum in tests:", max_density)


def check_rounding():
    # In small test rings build the actual one-column replacement graph.
    for D in (4,12,20):
        units = [p for p in range(D) if gcd(p,D)==1]
        for allowed in (units,units[::2],units[:1]):
            states = [(s,p,x) for s in (1,-1) for p in allowed for x in range(D)]
            adj = {t:set() for t in states}
            for U,V in product(range(D),repeat=2):
                good = [(s,p,x) for s,p,x in states
                        if ((p*U-x*V if s==1 else x*U-p*V)-2)%D==0]
                for t in good:
                    adj[t].update(good)
            start = states[0]
            reached = {start}
            for _ in range(6):
                reached.update(set().union(*(adj[t] for t in reached)))
            assert reached == set(states)
    print("Rounding graph: connected for all test supports")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O to enable assertions.")
    check_lifts()
    check_two()
    check_support()
    check_special()
    check_rounding()
