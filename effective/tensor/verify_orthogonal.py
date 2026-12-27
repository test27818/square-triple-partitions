"""Finite checks for orthogonal_memory.md and orthogonal200.md."""
from fractions import Fraction as Q
from itertools import combinations, product
from math import factorial, prod

from verify_two_chances import log_bounds
from verify_two_sources import e_lower


primes=(3,5,7)
positions=(0,1,3,4,5)
V=sum(Q(1,p) for p in primes)


def choices(n,shift):
    """One band, with the n! ordered permutations grouped together."""
    tables=list(combinations(primes,n))
    rows={}
    for z,T in product(positions,tables):
        row=[]
        for b in T:
            for a in primes:
                if a in T:
                    continue
                common=set(T)-{b}
                D=prod(common)
                T1=tuple(sorted(common|{a}))
                for z1 in positions:
                    if (z1-z)%D:
                        continue
                    j=(z1-z)//D
                    k=2 if j==shift*(b-a) else (-1 if abs(j)<=5 else 0)
                    if k:
                        row.append((z1,T1,b,a,Q(k,n)))
        rows[z,T]=row
    return rows


def latent(n,rows,depth):
    """Average the entire path with one fixed line for each prime."""
    out=[Q(0)]*(depth+1)
    for line in product(*(range(p+1) for p in primes)):
        h=dict(zip(primes,line))
        keys={v for v in rows if all(h[p]==v[0]%p for p in v[1])}
        vec={v:Q(v[0]==0) for v in keys}
        for j in range(depth+1):
            out[j]+=sum(value for (z,T),value in vec.items() if not z)
            if j==depth:
                break
            vec={v:sum((w*vec[z1,T1]/V for z1,T1,b,a,w in rows[v]
                           if (z1,T1) in keys),Q()) for v in keys}
    scale=factorial(n)/V**n/prod(p+1 for p in primes)
    return [scale*v for v in out]


def compressed(n,rows,depth):
    """Use the uncentered positive transitions where appropriate, then center."""
    mass={}
    centers={p:{} for p in primes}
    for z,T in rows:
        inactive=tuple(p for p in primes if p not in T)
        weight=factorial(n)/V**n/prod(p+1 for p in T)
        # A missing coordinate uses the constant summand. A listed coordinate
        # uses counting weights 1/(p+1) on the p+1 possible lines.
        for states in product(*(range(-1,p+1) for p in inactive)):
            J=tuple((p,v) for p,v in zip(inactive,states) if v!=-1)
            key=z,T,J
            mass[key]=weight/prod(p+1 for p,v in J)
            for p,v in J:
                reduced=z,T,tuple((q,u) for q,u in J if q!=p)
                centers[p].setdefault(reduced,[]).append(key)

    op={v:{} for v in mass}
    for v in mass:
        z,T,J=v
        line=dict(J)
        for z1,T1,b,a,w in rows[z,T]:
            if a in line and line[a]!=z1%a:
                continue
            coef=w/V if a in line else w/(V*(a+1))
            rest=tuple((p,u) for p,u in J if p!=a)
            for J1 in (rest,tuple(sorted(rest+((b,z%b),)))):
                v1=z1,T1,J1
                op[v][v1]=op[v].get(v1,Q())+coef
                assert abs(len(J1)-len(J))<=1
    for v in op:
        for v1,w in op[v].items():
            assert w*mass[v]==op[v1][v]*mass[v1]
    vec={u: Q(u[0]==0 and not u[2]) for u in mass}
    out=[]
    for i in range(depth+1):
        out.append(sum(mass[u]*vec[u] for u in mass if u[0]==0 and not u[2]))
        if i==depth:
            break
        vec={v:sum((w*vec[u] for u,w in row.items()),Q()) for v,row in op.items()}
        for p in primes:
            for group in centers[p].values():
                assert len(group)==p+1
                mean=sum(vec[u] for u in group)/(p+1)
                for u in group:
                    vec[u]-=mean
        assert all(not val or len(u[2])<=i+1 for u,val in vec.items())
    return out,sum(map(len,op.values()))


def check_numeric():
    lo=lambda a:log_bounds(Q(a))[0]
    hi=lambda a:log_bounds(Q(a))[1]
    assert hi(4096)<Q('.042')*200 and hi(16384)<Q('.049')*200
    assert Q('.32')-(hi(16384)/2+Q('1.30'))/200>Q('.2892')
    assert Q('20.06')/4095<Q('.005')
    assert Q('4.01')/4095<Q('.001')
    assert Q(100,4095)<Q('.0245')
    assert hi(10**8)+3*hi(Q('.0245')*10**4)-12*lo(10)<Q('.038')*200
    assert hi(10**12)<Q('.14')*200
    assert (e_lower(Q('.79'))-1)**2*Q('.6931')>1
    assert Q(3,4*198)<Q('.005')
    assert Q('.1155')*16-Q('1.215')-Q('.020')-Q('.8')*16/200>0


if __name__=='__main__':
    check_numeric()
    for n in (1,2):
        for s in (-2,2):
            rows=choices(n,s)
            exact=latent(n,rows,4)
            test,total=compressed(n,rows,4)
            assert exact==test and test[4]>0
            print("slots",n,"shift",s,"directed entries",total,
                  "4-step moment",test[4])
    print("numeric and exact finite checks passed")

