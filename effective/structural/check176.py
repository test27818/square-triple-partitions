"""独立参数接合：100.4，55.1 或 55，标记成功率 0.0001，合并余量 3。"""
from fractions import Fraction as Q
from check164 import ex164
from check167 import checkblocks
from check168 import verify168
from check169 import exp_exact
from check171 import verify171

t=Q('100.4')
A=1250
sigma=Q('1e-19')
tau=A*sigma
B=Q('.49')
T=82*10**14
T1=2*T/B
eps=Q('1e-20')


def check_sparse():
    checkblocks()
    theta=Q('.0001')
    r=Q('2e-6')
    assert Q('.15')*r*A+7*tau/(r*r)==Q('.00059375')
    assert 2350**2*tau<theta*Q('.002628')**2
    assert 3600**2*Q('1e-22')<2350**2*sigma
    assert 201*t<ex164(11)
    c2=(Q('1.001')*7*100*11)**2*2*Q('.205')*A/(16*r*r)
    assert c2<Q('.000244')**2*ex164(Q('.64')*t)
    # 大端普通及例外，均不需要额外的大端上容斥。
    assert 3*2*10**13<Q('5e-9')*ex164(Q('.508')*t)
    assert (6*2*10**7)**5*A**2*Q('1e-90')<Q('3e-9')**5
    # 小端的两种固定余项。
    assert 10**100*(Q('.615')*A/(r*r))*2**8<Q('1e-25')**10*ex164(Q('10.16')*t)
    assert 10**100*(Q('.615')*A/(r*r))**9*Q('1e-60')**8<Q('1e-25')**10
    gap=(Q('.999')*Q('.00395')-Q('.00059375')-Q('.002628')-Q('.000244'))*theta-Q('1e-8')
    assert gap>Q('3.8e-8')
    print('176 middle margin',gap,float(gap))


def check_tail(h,rm):
    p,q=exp_exact(Q(h))
    k0=p/(2*T)
    k1=q/(2*T1)
    v=1/(A*B)
    assert Q('.500001')/(B*T)<(1-Q('1e-10'))*tau
    assert 2*T/B==Q(164*10**16,49)
    assert Q('1.02')/T<Q('1e-13')
    z0=Q('.501')*v+2*eps
    z1=v/(1-10*v)*(z0+Q(1111,3)/k0)+2*eps
    cost=Q('1.02')*k1*z1
    norm=1-z1-(Q(1111,3)*2*T1/p+z1)/Q('.24')
    assert cost<rm and norm>Q('.99985')
    ub=9400*(1000+3*rm)+1084000
    val=Q('.99')*p/(2*T1)
    assert ub<val
    print('176 h',h,'r',float(cost),'norm',float(norm),'bounds',ub,float(val))


if __name__=='__main__':
    verify168()
    verify171()
    check_sparse()
    check_tail('55.1',18)
    check_tail('55',17)
