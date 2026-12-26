"""Count test for typical_external.md. Uses integer label checks and direct DFT replication."""
from cmath import exp, pi
from math import gcd, lcm, isqrt
from collections import Counter,defaultdict
from itertools import combinations


def phi(m):
    return sum(gcd(i,m)==1 for i in range(m))


def word(h,ds,ts):
    # Reconstruct the Fourier coefficients of R-R0 independently.
    fs=defaultdict(complex)
    for d in ds:
        divs=[q for q in range(1,d+1) if not d%q]
        vals=[t for t in ts if gcd(t,d)==1]
        for q in divs:
            expected=len(ts)*phi(d)/(d*phi(q))
            counts=Counter(t%q for t in vals)
            for a in range(q):
                if gcd(a,q)!=1:
                    continue
                for u in range(q):
                    if gcd(u,q)==1:
                        fs[a,q]+=(counts[u]-expected)*exp(2j*pi*2*a*pow(u,-1,q)/q)/d
    for (a,q),(b,r) in combinations(fs,2):
        gap=abs(a*r-b*q)
        assert min(gap,q*r-gap)*max(ds)**2>=h*q*r
    for n in range(201):
        v=sum(value*exp(2j*pi*a*n/q) for (a,q),value in fs.items())
        direct=sum((n*t+2)%d==0 for t in ts for d in ds)
        expected=len(ts)*sum(1/d for d in ds if gcd(n,d)==1)
        assert abs(v-direct+expected)<1e-7


def collision(h,D,T):
    Y=D*T
    X=D*D
    ds=range(((D+1)//2+h-1)//h*h,3*D//5+1,h)
    ts=range((15*h*T+99)//100,20*h*T//100+1)
    results=defaultdict(list)
    total=0
    for d in ds:
        if d%2==0:
            continue
        for t in ts:
            if gcd(t,d)!=1:
                continue
            lo=(X+h-1)//h
            start=lo+(-2*pow(t,-1,d)-lo)%d
            for n in range(start,2*X//h+1,d):
                x=h*n
                a=d//h*t
                b=(n*t+2)//d
                assert X<=x<=2*X and 7*Y<100*a<13*Y and 24*Y<100*b<82*Y
                assert x*a*b+1==(n*t+1)**2 and len({x,a,b})==3
                total+=1
                results[n].append((d,t,a,b))
    count=0
    for n,rows in results.items():
        assert len(set(y[3] for y in rows))==len(rows)
        for (d,t,a,_),(d1,t1,a1,_) in combinations(rows,2):
            if a!=a1:
                continue
            count+=1
            assert d!=d1
            g=gcd(d,d1)
            u,v=d//g,d1//g
            assert g%h==0 and (u-v)%g==0
            assert t%v==0 and t1%u==0 and t//v==t1//u
            assert gcd(t,d)==gcd(t1,d1)==1
            assert lcm(d,d1)==d*d1//g
    print("h, D, T, total, nontrivial equal-left pairs:",h,D,T,total,count)
    return count


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Remove -O.")
    word(1,[15,21,25,27,33,35,39],list(range(10,27)))
    word(3,[15,21,27,33,39,45],list(range(7,153)))
    word(9,[27,45,63],list(range(9,201)))
    print("Composite frequencies and classes: three exact ranges, tolerance 1e-7")
    for h,D,T in [(1,119,115),(1,200,190),(1,360,312),(3,350,304),(5,403,367),(3,201,200)]:
        collision(h,D,T)
    # Force d=3*61, d'=3*67, t=67, t'=61: CRT is soluble since 61=67 mod 3.
    assert collision(1,360,350)>0
    assert collision(3,360,120)>0
