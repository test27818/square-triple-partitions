"""最高尾与主表的截断位置。仅为固定数量的有理数运算。"""
from fractions import Fraction as Q
from math import factorial as fac
from check164 import ex164

T0=341*10**13
b=Q(49,100)
rho=2/b
T1=rho*T0
T2=rho*T1
eps=Q('1e-23')
H0=ex164(58)
H1=sum(Q(58)**i/fac(i) for i in range(191))+Q(58)**191/fac(191)/(1-Q(58,192))+1
assert H0<=H1 and H1-H0<H1/10**18


def audit(name,A,t,high,r,sigma=Q('1e-19'),beta=b):
    q=1/(A*beta)
    s=1-10*q
    assert s>Q('.24')
    assert Q('.500001')/(beta*t)<A*sigma*(1-Q('1e-10'))
    assert Q(9)/(beta-Q('.02'))<10/beta
    z=Q('.501')*q+2*eps
    for i,a in enumerate(high):
        kmin=H0/(2*t)
        kmax=H1/(2*t)
        g=(a+111)/(3*kmin)
        norm=1-z-(z+g)/Q('.24')
        upper=z*kmax*Q('1.02')
        if i==len(high)-1:
            assert norm>Q('.99')
            assert upper<r
            main=9400*(a+3*r)+1084000
            assert main<Q('.99')*kmin
            print(name,'M',float(upper),'norm',float(norm),'weak upper',main,
                  'lower',float(Q('.99')*kmin))
            return
        z=q*(g+z)/s+2*eps
        t*=2/beta


def verify165():
    assert 8800+7300*rho<38600 and 8800+7300*rho*rho<130416
    assert T1>10**16 and T2<6*10**16
    assert 11/ex164(Q(115,2))<eps/2 and Q(100,1)/ex164(200)<eps/2
    audit('old-two',3000,Q(T0),[130416,38600,8800],3)
    audit('old-one',3000,Q(T0),[130416,38600],140)
    audit('last-two',735,T1,[38600,8800],561)
    audit('larger',600,Q(5*T0),[38600,8800],705)
    audit('new-lower',3000,Q(3335*10**12),[135000,40000],150,beta=Q('.4999'))


if __name__=='__main__':verify165()
