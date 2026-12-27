"""Verify a fixed upper bound for Sinkhorn factors on successful leaves of 76.
All probability comparisons use integers or fractions. No LP or search.
"""
from fractions import Fraction as F
from math import factorial

def w(i):
    return F('.2745')-(F('13.13')+(i-1)*F('.105'))/240

def ceil(x):
    return -(-x.numerator//x.denominator)

def cost(s):
    if s>=60:
        return 0
    x=F('.105')*(s-1)
    m=45
    a=sum(x**n/factorial(n) for n in range(m+1))
    b=a+x**(m+1)/factorial(m+1)/(1-x/(m+2))
    assert ceil(1000/a)==ceil(1000/b)
    return ceil(1000/a)

def check_rows():
    # A lower bound for the true Bernoulli probability of one occupied band.
    y=F('.10498')
    assert (1-F(199,2000))*(1+y+y*y/2+y**3/6)>1
    assert sum(cost(s) for s in range(31,60))==422
    assert sum(cost(287-i) for i in range(244,259))==427
    assert sum(cost(287-i) for i in range(244,260))==486
    assert sum(w(i) for i in range(244,259))==F('1.65625')
    assert w(243)>F('.1139')
    requests={75:113,120:213,182:414,245:613,290:708}
    targets={}
    for u in requests:
        k=ceil(F(u,100)/w(243))
        targets.setdefault(k,[]).append(u)
    # All suffix distributions are read off the same 243-step polynomial.
    dp=[1]+[0]*530
    prob={}
    for i in range(243,0,-1):
        points=int(100*w(i))
        for j in range(530,-1,-1):
            dp[j]=1801*dp[j]+(199*dp[j-points] if j>=points else 0)
        for u in targets.get(i-1,[]):
            hit=1-F(sum(dp[:531-u]),2000**(244-i))
            prob[u]=(1-F(1801,2000)**14)*hit
            assert prob[u] > F(requests[u],1000)
            print('u in hundredths',u,'suffix probability in millionths',
                  int(prob[u]*10**6))
    # These two numbers are the inputs from the published 76 certificate.
    a=F('.083772789')
    miss=F('.003483272')
    c=(1-2*miss/a)/(1-miss)
    assert c>F('.92')
    assert set(prob)==set(requests)
    for l,r in [(a,F('.708')),(F('.113'),F('.613')),(F('.213'),F('.414'))]:
        assert 19*F('.92')*l*r>1
    print('all successful leaf products below 19')

if __name__=='__main__':
    check_rows()
