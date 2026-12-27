"""Threshold checks for the sparse prime/column interface at t>=100.
No claim about existence of suitable marker bands or determinant small arcs.
"""
from fractions import Fraction as F
from math import prod
from sparse120 import log_pair,exp_lo
one=F(1)
def log_hi(z):
    return log_pair(z)[1]
def check():
    t=100
    lower=F(".00002")
    assert log_hi(F("1.5"))<F(".406")
    assert t-F(".406")-3*log_hi(F(t))>F(".857")*t
    assert F(t+2,t**3)+F("1.33")*F(".694")/(F(".857")*t)<F(".011")
    assert (F(".17")-F(".00054")-F(".00881")-F(".011")-F(".00007"))/12>F(".012402")
    assert F(".0124")-F(".00881")-F(".00270")-F(".00018")-F(".00054")==F(".00017")
    assert F(".0000006")*exp_lo(t-F(".406"))>10**30
    assert exp_lo(t-60-F(".406"))>4*10**5
    assert 2*(20*t*t+2)<F(".00001")*F(2,3)*exp_lo(F(".64")*t)
    assert 20*t*log_pair(F(10*t,3))[0]>10000
    assert 2*(2*10**4*t+2)<exp_lo(F(".16")*t)
    assert 10**6+1<exp_lo(F(".09")*t+12)
    assert 5300*F(".694")+9*F("2.303")<37*t
    # effective_primes (8),(9): omega^-1 <= 920 L^(2/3) (t+2)^(1/3)
    assert 7**2<F("3.66")**3
    assert 4*F("61.5")*F("3.66")<901
    assert 4*F("10.5")*180*t<exp_lo(F(2*t,3))
    assert 4*t*t < 800*exp_lo(F(t,6))
    assert lower*exp_lo(F(t,3))>13000*920*t*F("4.68")
    assert t+2<F("4.68")**3
    assert lower*exp_lo(t)>10**7*t
    # Prime formulas at smaller baseline x'=X^.001.
    d=10**5*(40000+200+30)/F(".03")
    u=log_hi(d)
    threshold=3*u+4*log_hi(u)
    assert threshold<90< t-log_hi(F(1500))
    assert t-log_hi(F(1500))>F(".92")*t
    assert 200*F(".92")>180 and 40000*F(".92")>30000
    assert lower*exp_lo(F(".365")*t)/(F("1.27")*t)**2>40000*t
    assert 10**14<exp_lo(F(".508")*t)/10**8
    print("principals",float(threshold),"low conductor cutoff 1.27")
    # Major arcs: powers before multiplication.
    C,A,D=160,120,4000
    B1,B2,P=1500,8000,20000
    raw=10*A+20+9*A+2
    assert raw==2302
    assert raw+4*C+10-3*B1<-1500
    assert max(-2*D+4*C+8+B1,-8000+2*C+3,4*C+3*B2-2*P)<-5800
    assert 2*(3*A+20+4)<770
    assert raw+B1+2+770-5800<-1200
    assert P+6*A+80+1000<30000
    assert 10**50*80*11**16<exp_lo(4*t)
    # Screening / Schur.
    v=F(".00270")
    cost=F("1.002")*(prod((t-F("9.8"))/(F("1.16")*t-j) for j in range(29))+F(".059012")+F(".001591"))
    row=F(".00443789")*(F(".99")-cost)
    assert cost<F(".093") and row>F(".00395")
    D=F("1.16")*log_hi(F(2))+(log_hi(F(91*60*4))+F("31.502")+F("27.072"))/t
    assert D<F("1.49")
    print("pre-sieve",float(cost),"root",float(row),"Schur",float(D))
    c=(30*82*25*100*12*11*F("1.001"))**2*F(2)*F(".615")*3000/F("4e-12")
    for start,th,fee,rate in [(100,".001",".0007","3.262"),
                               (100,".0005",".0002","3.287"),
                               (110,".001",".0007","3.18"),
                               (110,".0005",".0002","3.203")]:
        assert c<F(fee)**2*exp_lo((F(rate)-F("2.36"))*start,250)
        theta=F(th)
        left=F(".89")*(F(".00395")*theta-F("1e-9"))-theta*(F(".00130")+F(fee))-F("4e-8")
        assert left>0 and left**2>2350**2*F("3e-16")*theta
    # 77, middle table. Only actual scale / norm / exponent matching.
    t0=F("120.4")
    def w(i):return F(".273")-(F("13.09")+(i-1)*F(".065"))/(2*t0)
    g=F(".36")-(F("13.09")+279*F(".065"))/t0
    assert 466<4*t0 and 25*w(1)+F("11.5")*g<F("6.98") and 78*w(466)>7
    b=(466*F(".06503")/2-F(".35")*26*F(".06497"))/t0
    assert b<F(".12094")
    for target,required in [("6.98","3.111"),("7","3.132")]:
        E=F(target)-F(".14")-13/t0-2
        assert E>F("1.375415")+2*b+F(required)
        print("77 at",target,"E",float(E),"b",float(b),"margin",float(E-F("1.375415")-2*b-F(required)))
if __name__=="__main__":
    if not __debug__:raise RuntimeError("Run without -O")
    check()
