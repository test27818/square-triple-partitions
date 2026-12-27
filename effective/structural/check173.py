"""小分母 22 和 m_1>=500t 的中段算术、截断及总量门槛。"""
from fractions import Fraction as Q
from math import factorial as fac
from check164 import ex164
from check169 import exp_exact
from check167 import checkblocks
from check172 import small172,tail172


def tail173():
    a,c=exp_exact(Q(55))
    a-=1  # 允许 H=floor(exp(55)) 或 ceil(exp(55))
    q=1/(1250*Q('.49'))
    v=82*10**14
    K0=a/(2*v)
    K1=49*c/(400*v)
    assert Q('.500001')/(Q('.49')*v)<1250*Q('1e-19')*(1-Q('1e-10'))
    eps=Q('1e-20')
    B0=Q(1111,3)/K0
    B1=Q(1111,3)*v*400/(49*a)
    z0=Q('.501')*q+2*eps
    z1=q*(z0+B0)/(1-10*q)+2*eps
    r=Q('1.02')*K1*z1
    norm=1-z1-(z1+B1)/Q('.24')
    assert r<17 and norm>Q('.999')
    lower=Q('.99')*a*49/(400*v)
    upper=9400*(1000+3*17)+1084000
    assert upper==10963400 and lower>11380305
    print('110: K0, r, normalized, final bounds',float(K0),float(r),float(norm),upper,float(lower))


def reduced():
    t=100
    # 22 的低频补齐，500t 的带和及短位取整。
    assert 10**40*t*80*11**16<ex164(Q('3.8')*t)*Q('1e-60')
    assert 2*ex164(10)<500*t
    assert ex164(Q('.12'))>Q('1.12')
    assert sum(Q(101,10)**i/fac(i) for i in range(56))+2*Q(101,10)**56/fac(56)<250*t
    assert 10**6<ex164(Q('.09')*t+10)/2
    assert 3**4<ex164(5)
    assert 2**5500*10**60<ex164(41*t)
    assert 4*Q(1,500*t)<Q('.01')
    assert 10**5<ex164(Q('.12')*t)
    assert ex164(11)>201*t
    print('new 22/500 arithmetic verified')


def loss110():
    C=2*10**7*Q('.09')
    assert C**5*1250**2*Q('1e-90')<Q('3.2e-11')**5
    # t=110 可以按例外导子 1.25 检验。
    assert C**10*1250<Q('5e-12')**10*ex164(Q('3.75')*110)
    assert 3*(Q('3.2e-11')+Q('5e-12'))<Q('1.2e-10')
    assert 10**100*(Q('.615')*1250/Q('4e-12'))*2**8<(
        Q('1e-25')**10*ex164(Q('10')*110))
    assert 10**100*(Q('.615')*1250/Q('4e-12'))**9*Q('1e-60')**8<Q('1e-25')**10
    print('110 errors OK')


def soft(A,S,t,theta,z,c,fee,mult=Q(7)):
    a=Q(z,10**6)
    th=Q(theta)
    tau=A*Q(S)
    E=(Q('1.001')*mult*100*11*th)**2*2*Q('.205')*A/(16*a*a)/ex164((Q(c)-Q('2.36'))*t)
    large=212**2*tau*th
    rem=(Q('.999')*Q('.00395')-Q('.15')*a*A-7*tau/(a*a))*th-Q(fee)-Q('1e-11')
    assert rem>0 and rem*rem>E+large and (rem*rem-E-large)**2>4*E*large
    print('combined',A,S,t,theta,z,c)


def run173():
    tail173()
    tail172()
    reduced()
    checkblocks()
    small172()
    loss110()
    for th,z,c in [('1e-6',4,'2.94'),('2e-6',5,'2.92'),('5e-6',7,'2.90'),('1e-5',8,'2.89'),('5e-5',10,'2.89')]:
        soft(1250,'1e-19',110,th,z,c,'3e-10')
    for th,z,c in [('1e-6',15,'2.93'),('2e-6',20,'2.92'),('1e-5',25,'2.91'),('5e-5',27,'2.90')]:
        soft(450,'8e-20',100,th,z,c,'6e-10')


if __name__=='__main__':run173()
