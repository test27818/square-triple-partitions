"""Independent small-integer attempts to falsify the new results. Python 3."""
from fractions import Fraction
from itertools import product, combinations_with_replacement
from collections import Counter
from math import gcd, isqrt


def whole(x, p, q, r):
    assert r*r == 1+x*p*q
    return sum((r-1)%w == 0 or (r+1)%w == 0 for w in (x,p,q))


def rigidity():
    # Test the *exact* cuts in the descent, not an unquantified asymptotic.
    counts = Counter()
    for x in range(15, 181):
        for k in range(1, 5):
            m = k*x+1
            z = k*k*x+2*k
            for u in range(x+1,12*k*x*x+1,x):
                # Alternate positive root classes are handled below for
                # x <= 70. This pass stresses the +/- formulas constructively.
                if (u-1)//x > 12*k*k*x:
                    break
                d = (u*u-1)//x
                if d <= z:
                    continue
                v = isqrt(z*d+1)
                if v*v == z*d+1:
                    test_one(x,k,u,v,counts)
    for x in range(3,71):
        for k in range(1,4):
            z=k*k*x+2*k
            for u0 in range(x):
                if (u0*u0-1)%x:
                    continue
                for u in range(u0,12*k*k*x*x+1,x):
                    d=(u*u-1)//x
                    if d <= z:
                        continue
                    v=isqrt(z*d+1)
                    if v*v==z*d+1:
                        test_one(x,k,u,v,counts)
    for t in range(3,1000,2):
        m=(t*t+1)//2
        x,z=m-1,m+1
        p,q=2*m*t,2*t*(t*t+2)
        assert whole(x,p,q,2*m*(2*m-1)-1) >= 2
        assert whole(z,p,q,2*m*(2*m+1)-1) == 1
    assert counts[1]>0 and counts[-1]>0 and counts["split"]>0
    print("Descent and forced splitting (overlapping passes):",dict(counts))


def test_one(x,k,u,v,counts):
    m,z=k*x+1,k*k*x+2*k
    D=(u*u-1)//x
    a,b=m*u-x*v,m*v-z*u
    assert min(a,b)>0
    d=(a*a-1)//x
    assert a*a==1+x*d and b*b==1+z*d
    if d==0:
        assert D==x+z+2*m
        return
    if k*k>=2*k*isqrt(x)-1:
        return
    assert d>x
    r=b-k*a
    s=a-r*x
    assert r>0 and s>0 and (s*s-1)%x==0
    if s*s>=x:
        return
    sig=r-k
    assert sig in (-1,1) and s==1
    F,G=m+sig*x,z+sig*m
    assert D==4*m*F*G
    counts[sig]+=1
    if x>75:
        return
    for P in range(2*max(F,G,m)+1,isqrt(D)+1):
        if D%P:
            continue
        Q=D//P
        expected = any(p%(2*F)==0 and q%(2*G)==0 for p,q in ((P,Q),(Q,P)))
        observed = min(whole(x,P,Q,u),whole(z,P,Q,v))>=2
        assert observed == expected
        counts["split"]+=observed


def frequency():
    for Q,H in (([11,13,17,19],3),([17,19,23,29,31],5)):
        seq = [Fraction(h,q) for h in range(1,H+1) for q in Q]
        rec = Counter(sum(row) for row in product(seq, repeat=3))
        mod = 1+6*H*max(Q)**5
        while any(gcd(q,mod)>1 for q in Q) or mod%2:
            mod += 1
        seq_mod = [h*pow(q,-1,mod)%mod for h in range(1,H+1) for q in Q]
        rec_mod = Counter(sum(row)%mod for row in product(seq_mod,repeat=3))
        assert sorted(rec.values()) == sorted(rec_mod.values())
        # A collision may come from different multisets of numerator pairs.
        assert Fraction(1,Q[0])+Fraction(3,Q[0])==2*Fraction(2,Q[0])
        print("Triple-sum collision:",len(Q),H,mod,sum(a*a for a in rec.values()))


def reverse():
    for m in range(1,6):
        q=2**m
        def rev(t):
            return int(format(t,'0%db'%(2*m))[::-1],2)
        for a,b in combinations_with_replacement(range(q*q),2):
            if a!=b and a//q==b//q:
                assert rev(a)//q!=rev(b)//q
    print("Reversed leaf matching: half-depths 1 through 5")


def balanced():
    n=0
    for X in (10**4,10**6):
        for p in range(isqrt(X)//10,isqrt(X)//8+1):
            if not all(p%i for i in range(2,isqrt(p)+1)):
                continue
            for k in range(2,60,2):
                if k%p==0:
                    continue
                for x in range(X+(-X-pow(k,-1,p))%p,2*X,p*13):
                    m,z=k*x+1,k*k*x+2*k
                    P,Q=2*p*(m+z),2*(m//p)*(m+x)
                    assert x<z<P<Q and Q>=32*P
                    assert whole(x,P,Q,2*m*(m+x)-1)>=2
                    assert whole(z,P,Q,2*m*(m+z)-1)>=2
                    n+=1
    print("Balanced re-splits checked:",n)


def capacity():
    # Parameterized families in capacity.md. Include j=1 near the linear end.
    ordinary, preserved = 0, 0
    for s in range(3,42):
        for j in range(1,323):
            t = j*s+1
            x,z = j*s*s+2*s,j*(s+1)**2+2*(s+1)
            m = x+t
            assert x*z+1 == m*m and t*(t+j)==j*m+1
            u,v = 2*m*t-1,2*m*(t+j)+1
            for L in range(1,isqrt(j)+1):
                if t%L:
                    continue
                p,q=2*m*L,2*(t//L)*(t+j)
                assert len({x,z,p,q})==4
                assert whole(x,p,q,u)>=2 and whole(z,p,q,v)>=1
                assert (m*u-x*v)**2==1+x*j
                assert (m*v-z*u)**2==1+z*j
                ordinary+=1
            for d in range(max(1,isqrt(x)//5),isqrt(x)//4+1):
                if m%d:
                    continue
                p,q = 2*t*d,2*(t+j)*(m//d)
                assert whole(x,p,q,u)>=2 and whole(z,p,q,v)>=2
                preserved+=1
    print("Capacity product checks and two-whole re-splits:",ordinary,preserved)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Remove -O to enable assertions.")
    rigidity()
    frequency()
    reverse()
    balanced()
    capacity()
