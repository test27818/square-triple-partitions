"""较低 t 的附加点交数、七等分窗口的常数及高度。"""
from fractions import Fraction as Q
from check164 import ex164


def verify168():
    s=Q(98)
    L=ex164(s)
    assert L>10**42
    assert Q(5,16)>1/s+Q(15,8)*Q(9,2)/(20+Q(9,2)*s)
    # e^15 < 3270000
    from math import factorial
    assert (sum(Q(1,factorial(i)) for i in range(21))+Q(2,factorial(21)))**15<3270000
    c=Q(3270000,5**15*2**6*3**4*4)
    assert 2*5**4*c<Q('.051')**4
    assert 126000<400**3
    e=ex164(5*s/16)
    assert (40000*s)**8*Q('.052')**4*7**2*2*(20+Q(9,2)*s)**15<(Q('.0079')*e)**8
    assert Q(11)/ex164(s/2)<Q('1e-20')
    assert 1-Q(1,8*s)>Q('.9987')
    assert 4*Q('.9987')*Q('.999')-Q('.002')>Q('3.98')
    assert 100*s*(Q(68*10,10**21)+Q(1,10**50))<Q('.001')
    assert L>10**5*s
    # explicit_cycle (7) and the Euler product.
    assert (s+3)*Q('1.97')/2<Q('1.1')*s
    assert ex164(Q('.67'))<Q('1.96')
    assert sum(Q(1,factorial(i))*Q('.67')**i for i in range(21))+Q(2,factorial(21))<Q('1.97')
    assert Q('.62')+Q(4,s)+Q(5,10**21)<Q('.67')
    assert Q('.16')>Q('.4')**2-Q('1e-18')
    assert Q('.3873')**2>Q('.15')
    assert Q(14)*Q('.56')/Q('.0127')<620
    assert Q(4,3)*620*Q('1.1')<1000
    assert 12*10**12*1000*30*s**2*2000*s/L < Q('1e-8')
    assert 2*8*1000*s*(2*Q(68*10,10**21)+Q(2,10**50))<Q('1e-7')
    assert 7*2*(620*1200+15000)*Q(1,10**12)<Q('.0001')
    assert 1-Q(1,8*s)-Q('.0002')>Q('.998')
    assert (2*Q('.998')-Q('1.002'))/(2*Q('.998')+Q('1.002'))>Q('.331')
    assert 4/(2*Q('.998')+Q('1.002'))<Q('1.335')
    assert Q('1.335')*3*2*Q('1.002')<Q('8.1')
    print('168 OK')


if __name__=='__main__':verify168()
