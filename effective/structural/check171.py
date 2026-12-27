"""百进壳下端 X_*=ceil(exp(exp(120))) 的 8/3 次方整数收尾。"""
from fractions import Fraction as Q
from explicit import verify,log_bounds,hi,lo
from check164 import ex164


def verify171():
    verify()
    L=10**25
    assert ex164(60)>L
    assert ex164(6)>400
    # 对所有 l=log X>=exp(60) 的度上界。
    assert Q('.001')+(Q(1,400)+Q(1,54))*hi(2)+Q('.001')<Q('.020')
    assert hi(2*24*128)+3*hi(1+2*L/lo(2))+7+4*hi(Q(8,5)*L)<Q('.001')*L
    a=Q(121,100)
    d=Q(6,5)
    nu=Q(8,3)
    assert a*(2+Q(4,21))==Q(2783,1050)<nu
    assert hi(100)+Q(1,10**6)<13/nu
    high=a*L+24
    low=a*L
    tt=high/21+hi(2)
    mm=113+hi(high)
    kk=36+8*hi(L)
    assert low/462>hi(2200)
    assert low>420*hi(2) and tt*2+hi(10**12)<a*L
    assert (a-d)*L>hi(10**8)
    assert hi(2)+a*L+L/2<Q(5,2)*L
    assert hi(10**7)+2*high+4*tt<nu*L
    assert hi(10**5)+mm+2*tt<Q('.19')*L
    assert 2*mm-low/21<-55
    assert 25+mm+hi(10**4)+kk+L-a*L<-Q('.20')*L
    assert hi(66*10**2)+15+2*hi(L)+d*L/2-a*L<0
    assert Q('.01')*L>hi(4)
    assert hi(280)+Q('.04')*(d*L+hi(100))<(d-1)*L
    assert hi(280)+Q('.02')*(nu*L+13)<(d-1)*L
    assert hi(40)+Q('.04')*(nu*L+13)<Q('.20')*L
    # 测试的尾指数、独立条件下的冲突预算。
    assert Q('.36')-Q('.02')-Q('.19')==Q('.15')
    assert Q(1,2)*(1-2*Q('1.72')/10)>Q(1,4)
    assert hi(5)+nu*L+13<Q(1,4)*L**2
    assert 2*hi(L)<Q('.15')*L
    # 取整后的 n 充分上界。
    assert ex164(120)>10**50
    assert hi(nu)+Q(1,10**47)<Q('.981')
    assert hi(101)+2<Q(10)
    print('171 OK',float(nu-a*(2+Q(4,21))),float(hi(nu)))


if __name__=='__main__':verify171()
