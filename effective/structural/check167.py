"""变化和商长度，按实际根质量归一。只用整数和有理数核对。"""
from fractions import Fraction as Q
from math import isqrt
from check164 import ex164


def r167(a):
    if not a:return Q(0)
    return Q(isqrt(a.numerator*10**20//a.denominator)+1,10**10)


def checkblocks():
    total=Q()
    for j in range(7):
        v=Q(2**j,128)
        M=Q()
        for i in range(10):
            u=Q(2**i,100)
            if u*u*v>1:continue
            assert u*v>=Q('0.000078')
            M+=r167(u)
        total+=8*v*M*M
    assert total<145
    assert Q(1,91)*20*20*Q('1.001')*145<26*26
    assert Q(1,91)*60*Q('1.001')**2*145 < 2*7*7
    assert Q(4)/Q('.693')+Q(3,100)<6
    assert Q('10.2')*Q('.205')*Q(4,27)*20<7
    assert 3600**2*Q('1e-22')<2350**2*Q('1e-20')
    print('block bound',float(total))


def test(A,S,x,theta,c,t='121.4',constant=26,vguard=True,leaf=False):
    X=Q(x,10**6)
    th=Q(theta)
    tau=A*Q(S)
    t=Q(t)
    assert ex164(11)>201*t and t>=120
    assert th>=Q('.0005')
    assert X>=Q('2e-6') and A<=3000 and Q('1e-20')<=Q(S)<=Q('1e-19')
    if vguard: assert Q('.615')*3000*X*X>=20*Q('.205')*Q(4,27)*A*Q('4e-12')
    ordinary=7*th*tau/(X*X)
    low=Q('.15')*th*X*A
    root=Q('.999')*Q('.00395')*th
    c2=(constant*100*11)**2*2*Q('.205')*A/(16*X*X)
    if leaf:c2*=(Q('1.001')*th)**2
    E=r167(c2/ex164((Q(c)-Q('2.36'))*t))
    loss=low+ordinary+r167(2350**2*tau*th)+Q('1e-7')+E
    assert loss+Q('1e-9')<root,(A,theta,c,float(root-loss))
    print(A,x,t,theta,c,'leaf',leaf,'orth',float(E),'margin',float(root-loss))


def run():
    checkblocks()
    for A,S,x,levels in [
            (250,'1e-19',46,[('.0005','2.945'),('.001','2.93'),('.002','2.92'),('.005','2.90'),('.02','2.88')]),
            (300,'1e-19',40,[('.0005','2.95'),('.001','2.94'),('.002','2.92'),('.003','2.915'),('.005','2.91'),('.008','2.90'),('.02','2.88')]),
            (800,'1e-20',15,[('.0005','2.97'),('.001','2.96'),('.005','2.93')]),
            (735,'1e-19',15,[('.0005','2.98'),('.001','2.96'),('.005','2.94')]),
            (3000,'1e-19',2,[('.0005','3.04'),('.001','3.01')])]:
        for th,c in levels:test(A,S,x,th,c)
    for A,S,x,c,d in [(250,'1e-19',46,'2.825','2.82'),
                     (300,'1e-19',40,'2.83','2.825'),
                     (735,'1e-19',15,'2.86','2.85'),
                     (800,'1e-20',15,'2.85','2.845'),
                     (3000,'1e-19',2,'2.92','2.91')]:
        test(A,S,x,'.0005',c,t='120',leaf=True)
        test(A,S,x,'.0005',d,t='121.4',leaf=True)
        test(A,S,x,'.0005',Q(c)-Q('.02'),t='120',constant=7,leaf=True)
        test(A,S,x,'.0005',Q(d)-Q('.02'),t='121.4',constant=7,leaf=True)


if __name__=='__main__':run()
