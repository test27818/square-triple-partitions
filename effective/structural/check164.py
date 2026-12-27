"""第 164 稿的有限有理数核对。"""
from fractions import Fraction as Q
from math import factorial


def ex164(x):
    x=Q(x)
    assert x>=0
    v=1+x.numerator//x.denominator
    a=x/v
    return sum(a**i/factorial(i) for i in range(26))**v


def verify164():
    s=Q(115)
    L=ex164(s)
    assert L>10**49
    assert (1+Q('2.51'))**2*(Q('.5')+2/L)<7
    assert ex164(Q('2.51'))>Q('1.1')/Q('.09')
    assert ex164(4)>Q('1.1')/Q('.045')
    assert 8*(1+Q('1.10')/Q('.045'))<210
    assert 1800**2*420<40000**2
    assert Q(5,16)>1/s+Q(15,8)*18/(1+18*s)
    e=ex164(5*s/16)
    assert (40000*s)**8*7**6*2*(1+18*s)**15<(Q('.00881')*e)**8
    # X^(.001)>ell^100 时所有 X 的快速余项可以统一放大。
    assert L>10**5*s
    assert 40000*s*8*4/L**98<Q('1e-6')
    assert Q('.00881')+Q('1e-6')<Q('.01')
    assert Q(1,8*s)<Q('.0011')
    assert 100*s*(Q(68*11,10**24)+Q(10**5,10**50))<Q('.001')
    assert 32*10**6*s**3/L<Q('.001')
    assert 4*Q('.9989')*Q('.999')-Q('.002')>Q('3.98')
    assert Q(85,18)*Q('1.001')+Q('.003')<Q('4.74')
    assert Q('.315')*2*21600<14000 and Q('.315')*3*Q('9.48')<9
    assert Q('.25')-Q('.315')*Q('.02')>Q('.24')
    print('164 OK')


if __name__=='__main__':verify164()
