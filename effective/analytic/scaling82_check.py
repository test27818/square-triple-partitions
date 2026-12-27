"""Two fixed prefix distributions, integer recurrence and rational bounds.
The row and failure inputs come from checks/verify82.py.
"""
from fractions import Fraction as F
from math import factorial
from collections import defaultdict

a=F(".006125")
eps=F(".114198")
P=7669
DEN=100000
q=1-F(P,DEN)
C=2865

def w(i):
    return F(".2904")-(F("10.83")+F(".08")*(i-1))/F("200.8")
def points(i):
    return int(500*w(i))

def cost(s):
    x=F(".08")*(s-1)
    lo=sum(x**i/factorial(i) for i in range(46))
    hi=lo+x**46/factorial(46)/(1-x/47)
    assert -(-1000//lo)==-(-1000//hi)
    return -(-1000//lo)

def scores(n):
    Z=10**24
    g=points(n)
    d=[Z]+[0]*(C-1)
    T=[F(0)]*26
    for i in range(n,0,-1):
        if i<=25:
            T[i]=1-F(sum(d[:C-i*g]),Z)
        b=points(i)
        for j in range(C-1,-1,-1):
            d[j]=(d[j]*(DEN-P)+(d[j-b]*P if j>=b else 0)+DEN-1)//DEN
    T[0]=1-F(sum(d),Z)
    T=[max(F(0),max(T[:k+1])) for k in range(26)]
    D=[min(1,F(sum(d[:g*k]),Z)) for k in range(26)]+[F(1)]
    # The discrete distribution with these masses is dominated by
    # the real index; rounding is always against the desired lower bound.
    return T,[D[i+1]-D[i] for i in range(26)]

def certify():
    assert sum(cost(s) for s in range(43,80))<=466
    assert sum(cost(292-i) for i in range(233,253))>466
    assert sum(w(i) for i in range(233,252))<F("2.67")
    assert points(232)==72
    assert 1+F(".0798")+F(".0798")**2/2+F(".0798")**3/6 > 1/q
    dist=defaultdict(F)
    data={n:scores(n) for n in (232,241)}
    p0=q**18
    p2=1-q**9
    for n,pi,b in [(232,p0,1-p0),(232,1-p0-p2,F(1)),(241,p2,F(1))]:
        T,W=data[n]
        for u,z in zip(T,W):
            low=max(a,F(int(u*b*10**9),10**9))
            dist[low]+=pi*z
    assert sum(dist.values())==1
    s=I=row=lastC=F(0)
    Ftail=F(1)
    slope=F(1)/a
    for probability,mass in sorted(dist.items()):
        if mass==0:continue
        size=min(mass,F(".36")-s)
        assert s+size<probability
        prev=slope
        slope=Ftail/(probability-s)
        assert 0<=slope<=prev
        s+=size
        Ftail-=slope*size
        row+=(1-probability)*size
        cap=min(eps,row,(eps+s*s)/2)
        assert cap>=lastC
        I+=slope*(cap-lastC)
        lastC=cap
        if s==F(".36"):break
    assert lastC==eps and s==F(".36")
    print("I upper in 1e-8", -(-I*10**8//1))
    assert I<F(".424")
    M2=1/(1-2*I)
    T,_=data[232]
    A=[max(a,(1-p0)*v) for v in T]
    prod_min=min(A[k]*A[max(k,(1530-72*(k+1))//72)] for k in range(11))
    assert prod_min>F(".00174")
    print("M^2 below", -(-M2*10000//1),"/10000")
    print("leaf product below", -(-M2//prod_min))
    assert M2<7 and M2/prod_min<3800
    assert M2/a**2<420**2

if __name__=="__main__":
    certify()
