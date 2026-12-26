"""Verify the exact-array certificates, independently of the search algorithm.
Use Python 3.10 or later, without -O. No third-party imports.
"""
from functools import lru_cache
from math import gcd, isqrt, prod
from itertools import product
from pathlib import Path
import gzip
import sys

HERE = Path(__file__).resolve().parent
if not __debug__:
    raise SystemExit("Do not disable assertions.")


@lru_cache(None)
def is_odd_prime(a):
    return a > 2 and a % 2 == 1 and all(a % p for p in range(3, isqrt(a) + 1, 2))


@lru_cache(None)
def splits(a):
    """Every oriented coprime factorization, discarding trivial splits when possible."""
    pairs = tuple((u, a//u) for u in range(2, a) if a % u == 0 and gcd(u, a//u) == 1)
    return pairs or (((1, 1),) if a == 1 else ((1, a), (a, 1)))


def check_columns(columns):
    if prod(x for x, y in columns) - prod(y for x, y in columns) != 2:
        return False
    tops = [i for i, (x,y) in enumerate(columns) if y > 1 and is_odd_prime(x)]
    bottoms = [i for i, (x,y) in enumerate(columns) if x > 1 and is_odd_prime(y)]
    return any(i != j for i in tops for j in bottoms)


def eligible(a, b, c):
    p = a*b*c + 1
    return isqrt(p)**2 == p and any(check_columns(z) for z in product(splits(a),splits(b),splits(c)))


def excludes_small():
    bad = 0
    for i in range(1, 265):
        bad += not any(y > 1 and is_odd_prime(x) for x, y in splits(i))
        if i % 3 == 0:
            assert bad > i//3
    print("1..88 by counting. At N=264 the forced count is", bad)


def excludes_isolated():
    for n0,n1,v in [(94,126,281),(127,138,311),(139,139,361),(243,250,729)]:
        assert 1 <= v <= 3*n0
        for a in range(1, 3*n1):
            if a == v:
                continue
            for b in range(a+1, 3*n1+1):
                if b != v:
                    assert not eligible(a, b, v), (v,a,b)
        print(n0,n1,"isolated",v,"through",3*n1)


def excludes_dual():
    count = 0
    w = [0]+list(map(int, (HERE/"balanced_dual.txt").read_text().split()))
    assert len(w) == 280
    tests = [(279, w)]
    print("single integer weight, minimum/maximum",min(w),max(w))
    for n in range(89,94):
        vals = [sum(w[:3*n+1]) for bound,w in tests if bound>=3*n]
        assert min(vals)<0
        print(n, "weight sums",vals)
    for c in range(3,280):
        for b in range(2,c):
            for a in range(1,b):
                if eligible(a,b,c):
                    count += 1
                    for bound,w in tests:
                        if c<=bound:
                            assert w[a]+w[b]+w[c]>=0, (a,b,c)
    print("All",count,"admissible triples on [279] checked.")


def verify_certificates(path, start, stop):
    expected = {n for n in range(start,stop+1) if n>=140 and not 243<=n<=250}
    total = 0
    with gzip.open(path, "rt", encoding="ascii") as f:
        for line in f:
            n,*data=map(int,line.split())
            assert n in expected and len(data)==6*n, n
            expected.remove(n)
            used = []
            for j in range(0,len(data),6):
                labels=data[j:j+3]
                tops=data[j+3:j+6]
                used.extend(labels)
                assert all(1<=a<=3*n for a in labels)
                assert all(u>=1 and a%u==0 for a,u in zip(labels,tops))
                cols=tuple((u,a//u) for u,a in zip(tops,labels))
                assert all(pair in splits(a) for pair,a in zip(cols,labels))
                assert check_columns(cols), (n,labels,tops)
            assert sorted(used)==list(range(1,3*n+1)), n
            total += n
    assert not expected, sorted(expected)
    print(path.name, "OK,", total, "integer triples and arrays")


if __name__=="__main__":
    excludes_small()
    excludes_dual()
    excludes_isolated()
    source = Path(sys.argv[1]) if len(sys.argv)>1 else HERE/"balanced-140-1000.txt.gz"
    verify_certificates(source,140,1000)
