"""百档的 450 倍数，合并真实叶、共同商长度与大端分母权。"""
from fractions import Fraction as Q
from check164 import ex164
from check167 import checkblocks,r167
from check168 import verify168
from check169 import exp_exact


def small172():
    # 第一项为大端每个普通项，第二项为每个例外项。
    t=Q(100)
    L=ex164(t)
    assert L>10**43
    assert 2**5500*10**9<ex164(39*t)
    assert 2**5300*10**9<ex164(37*t)
    # 2^5500 * 10^9 * L^-87 < L^-48.
    assert Q('1.001')*128*750*150<2*10**7
    a=2*10**7*Q('.09')
    assert a**5*450**2*Q('1e-90')<Q('2.1e-11')**5
    assert a**10*450<Q('9.5e-11')**10*ex164(Q('3.81')*t)
    assert 3*Q('2.1e-11')+3*Q('9.5e-11')<Q('3.5e-10')
    assert Q('1e10')**10*(Q('.615')*450/Q('4e-12'))*2**8<(
        Q('1e-25')**10*ex164(Q('10.16')*t))
    assert Q('1e10')**10*(Q('.615')*450/Q('4e-12'))**9*Q('1e-60')**8<Q('1e-25')**10
    assert Q('1e130')*L**(-43)<Q('1e-20')
    assert Q(20)*Q('1e-25')<Q('1e-20')
    assert Q('.09')*2350<212
    assert 3600**2*Q('1e-22')<2350**2*Q('8e-20')
    assert Q(4)*Q('1.001')**2*L**(-1)<Q('1e-12')
    assert ex164(11)>201*t
    print('172 small OK')


def budget172(theta='1e-6',x=15,c='2.93',t=100,coefficient=7):
    t=Q(t)
    th=Q(theta)
    tau=Q('3.6e-17')
    A=450
    a=Q(x,10**6)
    c=Q(c)
    p=coefficient*100*11*Q('1.001')*th
    E=r167(p**2*2*Q('.205')*A/(16*a*a)/ex164((c-Q('2.36'))*t))
    # 最小一档需要低于 1e-10 的向上舍入。改在比较平方根以前合并。
    e=p**2*2*Q('.205')*A/(16*a*a)/ex164((c-Q('2.36'))*t)
    large=212**2*tau*th
    r=(Q('.999')*Q('.00395')-Q('.15')*a*A-7*tau/(a*a))*th-Q('6e-10')-Q('1e-11')
    assert r>0 and r*r>e+large and (r*r-e-large)**2>4*e*large,(theta,x,c)
    print('172',t,th,x,c,'orth upper',float(E),'post-scale reserve > 1e-8')


def tail172():
    H0,H1=exp_exact(Q('57.25'))
    eps=Q('1e-20')
    v=3*10**16
    b=Q('.49')
    q=1/(450*b)
    for A in (1000,1900):
        z0=Q('.501')*q+2*eps
        K0=H0/(2*v)
        K1=H1/(2*v*2/b)
        B0=Q(A+111,3)/K0
        B1=Q(A+111,3)*4*v/(b*H0)
        z1=q*(B0+z0)/(1-10*q)+2*eps
        r=Q('1.02')*K1*z1
        m=-((-r.numerator)//r.denominator)
        assert 1-z1-(B1+z1)/Q('.24')>Q('.999')
        if A==1000:assert m==329
        assert 9400*(A+3*m)+1084000<Q('.99')*H0/(2*v*2/b)
        print('172 tail',A,m,9400*(A+3*m)+1084000)
    assert ex164(100)>10**43
    assert Q(20)*(1/ex164(49))<Q('2e-20')


if __name__=='__main__':
    verify168()
    checkblocks()
    small172()
    for th,x,c in [('1e-6',15,'2.93'),('2e-6',20,'2.92'),('1e-5',25,'2.91'),('5e-5',27,'2.90')]:
        budget172(th,x,c)
    tail172()
