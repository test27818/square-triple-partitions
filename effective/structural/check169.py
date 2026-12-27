"""复核 78 后两档、宽度 450 和到 (H) 的精确常数。"""
from fractions import Fraction as Q
from math import factorial
from check164 import ex164,verify164
from explicit import verify,log_bounds


def exp_exact(x):
    assert 0<x<60
    m=64
    z=x/m
    a=sum(z**j/factorial(j) for j in range(24))
    b=a+2*z**24/factorial(24)
    return a**m,b**m+1


def audit169():
    verify164()
    verify()
    h=Q('57.25')
    a,c=exp_exact(h)
    assert c<ex164(Q('57.251'))
    assert log_bounds(Q(3,2))[0]>Q('.405')
    assert max(120,Q('57.251')*2,Q('57.251')+63)<Q('120.4')
    beta=Q('.49')
    t0=3*10**16
    q=1/(450*beta)
    sigma=Q('8e-20')
    assert Q('.500001')/(beta*t0)<450*sigma*(1-Q('1e-10'))
    eps=Q('1e-23')
    assert Q(11)/ex164(60)<eps/2
    assert Q(1,10**8)>Q(1,10**20)
    assert Q(9)/(beta-Q('.02'))<10/beta
    z=Q('.501')*q+2*eps
    for i in (0,1):
        T=t0*(2/beta)**i
        KL=a/(2*T)
        KH=c/(2*T)
        G=Q(1111,3)/KL
        R=Q('1.02')*KH*z
        D=(G+z)/(1-10*q)
        N=1-z-(G+z)/Q('.24')
        assert 1-10*q>Q('.24')
        assert 100*T<ex164(120*Q(9,2))
        print(i,'u',T,'K',float(KL),'G',float(G),'Z',float(z),'D',float(D),
              'R',float(R),'normalized',float(N))
        if i==1:
            assert R<329 and N>Q('.99989') and D<Q('.00002434')
            assert 9400*(1000+3*329)+1084000==19761800
            assert Q('.99')*KL>29512711
        z=q*D+2*eps
    # 参考 10 (1)，N_*=(101 M)^(7/2)，原题 n 用三分之一向上取整。
    assert ex164(120)>10**50>200*56>4000
    assert log_bounds(Q(7,2))[1]+Q(1,10**47)<Q('1.253')
    # 120.4 版高段子段及整格：所需点数与 180 无关。
    assert Q(1,250)*2**13>25 and Q(1,250)*2**9>2 and 13*9<128
    assert 4*Q('.693')*Q('.362')>1
    print('169 OK')


if __name__=='__main__':audit169()
