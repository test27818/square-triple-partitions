"""Regression tests for 07, 08 and the shell interface. Run python -B referee/check_final.py."""
from fractions import Fraction as F
from itertools import product
from math import gcd,isqrt


def det_tests():
    count=target=zero=0
    need_cross=None
    need_aux=None
    opposite_ok=None
    for A,B in ((3,5),(5,9),(7,11),(9,13),(11,7)):
        for k,r in ((31,37),(41,43),(53,59)):
            for n in range(1,1500):
                # All points in a kernel window narrower than either rough prime.
                for s in {B*k*n//(A*r),B*k*n//(A*r)+1}:
                    t=B*k*n-A*r*s
                    if s<1 or abs(t)>=min(k,r):
                        continue
                    count+=1
                    a,b=k*n+2,r*s+2
                    original=(a%A==0 and b%B==0 and a//A==b//B)
                    assert original==(t==2*(A-B))
                    crossed=gcd(A,n)==1 and gcd(B,s)==1
                    if t==0:
                        zero+=1
                        assert not crossed
                    if original:
                        target+=1
                        assert crossed
                        if gcd(B,n)>1 or gcd(A,s)>1:
                            opposite_ok=(A,B,k,n,r,s)
                    D=17
                    primitive=gcd(D*B*k,s)==1 and gcd(D*A*r,n)==1
                    assert primitive==(crossed and gcd(D,n*s)==1)
                    if not crossed and t and gcd(D,n*s)==1:
                        need_cross=(A,B,k,n,r,s,t)
                    if crossed and not primitive and original:
                        need_aux=(A,B,k,n,r,s,D)
    assert count and target and zero and need_aux and need_cross and opposite_ok
    # Shared marker can fool the determinant test.
    assert 3*31*3-3*31*3==0 and (31*3+2)%3!=0
    print("determinant tests, true target, zero:",count,target,zero)
    print("counterexample without cross-primitivity:",need_cross)
    print("counterexample without pad-primitivity:",need_aux)
    print("opposite pairing can share a prime:",opposite_ok)


def truncation_tests():
    pos=lambda x:max(0,x)
    cases=0
    for a,b,c in product(range(-13,14),repeat=3):
        for u,t in ((1,2),(2,3),(1,5),(3,7)):
            f=(a,b,c)
            g=lambda x,h:min(h,max(-2*h,x))
            h=lambda x:x-g(x,t)
            assert pos(sum(g(x,t) for x in f))<=pos(a+b+c)
            r1=pos(h(a)+h(b))
            r2=pos(a+b+c)+6*t+min(pos(h(a)),pos(-h(c)))+min(pos(h(b)),pos(-h(c)))
            assert r1<=r2
            for x in f:
                plus=pos(x-u)-pos(x-t)
                minus=pos(-x-2*u)-pos(-x-2*t)
                assert x==g(x,u)+plus-minus+h(x)
                assert abs(x)==abs(g(x,u))+plus+minus+abs(h(x))
            assert 2*abs(a)<=abs(a+b)+abs(b+c)+abs(c+a)
            cases+=1
    assert min(1,1)+min(1,1)+max(-1,-2)>0 # Symmetric clipping fails.
    print("signed truncation tests:",cases)


def parameters():
    assert F(1,4)+F(19,20)*F(7,8)==F(173,160)
    assert F(3,2)*F(1,400)>F(1,400)
    assert F(19,100)/12>F(1,101)
    assert F(86,100)**2*F(8,10)>F(58,100)
    assert (F(87,100)*F(101,100))**2*F(9,10)<F(7,10)
    for a,kappa in ((F(1,40),F(1,10**8)),(F(3,100),F(1,10**6))):
        assert 0<a<F(1,20)
        assert kappa<a/10000 and a<F(1,2)-kappa
        assert F(1,10**4)<a/160
        assert (1+a/40)*(2+a)<4
        assert 2*(a/1000)*(1+a/40)<a/100
        assert a/160-a/10000>a/170>a/300>a/10000
        assert a/100-a/10000>a/300
    print("rational exponent and rounding margins: passed")


def finite_obstruction(X):
    """An actual finite obstruction to an overstatement: it does not refute an eventual theorem."""
    S=range(X//100+1,X+1)
    used=set()
    count=0
    for a in S:
        for b in range(a+1,X+1):
            for c in range(b+1,X+1):
                y=a*b*c+1
                if isqrt(y)**2==y:
                    count+=1
                    used.update((a,b,c))
    return count,sorted(set(S)-used)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    det_tests()
    truncation_tests()
    parameters()
    for X in (3,6,20,80,120,200):
        print("X, number of edges, isolated labels:",X,*finite_obstruction(X))
