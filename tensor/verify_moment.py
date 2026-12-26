"""Exact toy tests for the signed-memory identities and their weighted adjoints.
No third-party packages. These finite checks are not asymptotic estimates.
"""
from fractions import Fraction as F
from itertools import product, permutations, combinations
from collections import Counter, defaultdict
from math import factorial, prod

if not __debug__:
    raise SystemExit("Run without -O")
q = F(1, 4)
rho = F(4, 5)
V = F(2, 3)


def words(length):
    def rec(prefix):
        if len(prefix) == length:
            yield tuple(prefix)
        else:
            for x in range(max(prefix, default=-1) + 2):
                yield from rec(prefix+[x])
    yield from rec([])


def direct(z, active, prime):
    charges = [F(1,2) if j in (0,len(z)-1) else q for j in range(len(z))]
    runs = sum(a and (j == 0 or not active[j-1]) for j,a in enumerate(active))
    return sum(prod(int(h == line) if a else (t if h == line else 1)
                    for h, a, t in zip(z,active,charges))
               for line in range(prime+1))/F(prime+1)*V**(-runs)


def memory(z, active, prime):
    # state = (has ever been born, pending line or None).
    charges = [F(1,2) if j in (0,len(z)-1) else q for j in range(len(z))]
    base = 1-sum(1-t for t in charges)/(prime+1)
    nu = 1/((prime+1)*base*V)
    a = {(active[0],None): nu if active[0] else F(1)}
    for j, line in enumerate(z):
        b = defaultdict(F)
        eta = 1-charges[j]
        for (born,pending),w in a.items():
            if pending == line:
                b[born,None] += w*(-eta/rho)
                b[born,pending] += w*charges[j]/rho**2
            else:
                b[born,pending] += w
            if not born:
                assert not active[j] and pending is None
                b[True,line] += w*nu*(-eta*V/rho)
        if j == len(z)-1:
            return base*sum(w for (born,pending),w in b.items() if pending is None)
        a = defaultdict(F)
        line2=z[j+1]
        for (born,pending),w in b.items():
            if pending == line:
                w *= rho
            if active[j]:
                assert pending is None and born
                if active[j+1]:
                    if line == line2:
                        a[True,None] += w
                else:
                    a[True,None] += w
                    a[True,line] += w*(rho if line == line2 else 1)
            elif active[j+1]:
                if pending == line2:
                    a[True,None] += w/V
                elif not born:
                    a[True,None] += w*nu
            else:
                a[born,pending] += w*(rho if pending == line2 else 1)


def test_mem():
    count = 0
    for n in (2,4,6):
        for z in words(n+1):
            if n == 6 and z[0] != z[-1]:
                continue
            for active in product((False,True),repeat=n+1):
                x = direct(z,active,7)
                y = memory(z,active,7)
                assert x == y, (z,active,x,y)
                count += 1
    print("Prime identity and entire one-prime histories:",count)


# One group with three possible primes. Anchors are abstract lines 0,1.
# The atoms need not sum to 1. Source and target positions can have any
# pattern of coincident and distinct anchor lines.
NU = [F(1,3),F(1,5),F(1,7)]
CAP = 3
ATOMS = len(NU)*2


def lists(n,cap):
    if not n:
        yield ()
        return
    for x in range(cap+1):
        for rest in lists(n-1,cap-x):
            yield (x,)+rest


def mass(mem):
    return prod(NU[i//2]**v/F(factorial(v)) for i,v in enumerate(mem))


def entries(mem):
    return [i for i,a in enumerate(mem) for _ in range(a)]


def hits(mem, pos):
    return sum(mem[p*2+l] for p,l in enumerate(pos))


def transfer(state, left, right, reverse):
    pending,p = state
    indexed = entries(pending)
    choices = [None]+[j for j,v in enumerate(indexed) if right[v//2]==v%2]
    src = rho**hits(pending,left)
    for pick in choices:
        for target in (range(len(NU)) if pick is None else [indexed[pick]//2]):
            if target == p:  # cross-edge ban
                continue
            for put in (0,1):
                m=list(pending)
                if pick is not None:
                    m[indexed[pick]]-=1
                if put:
                    m[2*p+left[p]]+=1
                if sum(m)>CAP:
                    continue
                w=src*rho**hits(m,right)
                if pick is None:
                    w*=NU[target]
                if (put if reverse else pick is not None):
                    w/=V
                yield (tuple(m),target),w


def test_transfer():
    count = 0
    mems = list(lists(ATOMS,CAP))
    for left in [(0,0,0), (0,1,0)]:
        for right in product((0,1),repeat=len(NU)):
            measures=[]
            for reverse in (False,True):
                pairs=defaultdict(F)
                for inp in product(mems,range(len(NU))):
                    mu=mass(inp[0])*NU[inp[1]]
                    z,z2=(right,left) if reverse else (left,right)
                    for out,w in transfer(inp,z,z2,reverse):
                        key=(out,inp) if reverse else (inp,out)
                        pairs[key]+=mu*w
                measures.append(pairs)
            assert measures[0]==measures[1]
            count+=len(measures[0])
    print("Forward and adjoint transfer masses including repeats:",count)


def ghost(mem, pos, reverse):
    indexed = entries(mem)
    h = [j for j,v in enumerate(indexed) if pos[v//2]==v%2]
    eta = 1-q
    delete, create = -eta/rho, -eta*V/rho
    if reverse:
        delete,create=create,delete
    for n in range(len(h)+1):
        for removed in combinations(h,n):
            m=list(mem)
            for j in removed:
                m[indexed[j]]-=1
            old=delete**n*(q/rho**2)**(len(h)-n)
            for length in range(CAP-sum(m)+1):
                for batch in product(range(len(NU)),repeat=length):
                    y=m[:]
                    for p in batch:
                        y[2*p+pos[p]]+=1
                    yield tuple(y), old*create**length*prod(NU[p] for p in batch)/factorial(length)


def test_ghost():
    pairs=[]
    pos=(0,1,0)
    for reverse in (False,True):
        wt=defaultdict(F)
        for mem in lists(ATOMS,CAP):
            mu=mass(mem)
            for out,w in ghost(mem,pos,reverse):
                wt[(out,mem) if reverse else (mem,out)]+=mu*w
        pairs.append(wt)
    assert pairs[0]==pairs[1]
    print("Ghost deletion/creation adjoint masses including repeats:",len(pairs[0]))


def cycles(perm):
    blocked=set()
    answer=[]
    for i in range(len(perm)):
        if i in blocked:
            continue
        group=[]
        while i not in blocked:
            blocked.add(i)
            group.append(i)
            i=perm[i]
        if len(group)>1:
            answer.append(tuple(sorted(group)))
    return tuple(sorted(answer))


def test_partitions(n):
    blocks=Counter(cycles(v) for v in permutations(range(n)))
    ranks=Counter()
    for b,m in blocks.items():
        rank=sum(len(c)-1 for c in b)
        assert m==prod(factorial(len(c)-1) for c in b)
        ranks[rank]+=m
    assert all(m <= n**(2*r) for r,m in ranks.items())
    count=0
    for v in product((None,0,1,2),repeat=n):
        total=0
        for b,m in blocks.items():
            if all(v[c[0]] is not None and all(v[t]==v[c[0]] for t in c) for c in b):
                total+=m*(-1)**sum(len(c)-1 for c in b)
        performed=[x for x in v if x is not None]
        assert total==int(len(set(performed))==len(performed))
        count+=1
    print("Performed flags and equality signs:",count,"cases",dict(ranks))


if __name__=="__main__":
    test_mem()
    test_transfer()
    test_ghost()
    test_partitions(6)
