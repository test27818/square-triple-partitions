"""Exact scalar and dyadic checks for sparse22.md. No search over marker outcomes."""
from fractions import Fraction as F
from math import prod,isqrt
from sparse120 import exp_lo,log_pair
o=F(1)
v=F(".00270")
T=F("100.4")
rho=F("4e-12")
def up_log(x):
    return log_pair(x)[1]
def up_sqrt(x,scale=10**12):
    return F(isqrt((x.numerator*scale*scale)//x.denominator)+1,scale)

def prefilter():
    r=F(".00443789")
    for t in (T,F("110.4")):
        u=prod((t-F("9.8"))/(F("1.16")*t-j) for j in range(29))
        cost=F("1.002")*(u+F(".059012")+F(".001591"))
        D=F("1.16")*up_log(F(2))+(up_log(F(91*60*4))+F("31.502")+F("27.072"))/t
        assert r*(F(".99")-cost)>F(".00395")
        assert D<(F("1.488") if t==T else F("1.426"))
        print("t",float(t),"sieve cost",float(cost),"D",float(D))
    assert 32*up_log(F(3))<36 and 500-1-36>450
    assert 2*26+40+50*F("2.303")/T-450<-350
    assert F(1000)<500*T and 10**6<exp_lo(F(".09")*T+10)
    assert log_pair(250*T)[0]-10/(500*T)>10
    assert 100000*10**6<exp_lo(T)
    # Filter: (3 log k)^k times e^2 for k>=20000, discard chi>4 log k.
    assert 2+T*(57-200*log_pair(F(4,3))[0])<0
    assert F(".62")+4/log_pair(F(20000))[0]+F(5,140)<log_pair(F(3))[0]

def amplitudes():
    assert F("1.01")*F("1.87")*F(".0002")*(F(181)/F("2.995"))**3/(100*F("1.5")**4)<F(".165")
    assert 36*F(".165")<6 and 6*F(".0103")<F(".25")**2
    # Local Gram inversion and an l2 coefficient vector, with radius L^A.
    assert 6*20*1000<exp_lo(F(".12")*T)
    assert 26+F("5.5")+F(".12")<32
    assert 1+F(18)*up_log(F(2))<14
    # Real u,w must satisfy u w^2<=1.002. We do not need the b' lower bound.
    g=F("1.0005")
    assert 8*g**2<F("8.01")
    y=0
    y0=0
    for j in range(7):
        u=F(2**j,128)
        a=b=F(0)
        for i in range(10):
            w=F(2**i,100)
            if u*w*w>F("1.002"):continue
            a+=up_sqrt(w**3)
            b+=w
        y+=u*u*a*a
        y0+=u*b*b
    real=F("8.01")*up_sqrt(F("8.02")*F("1.000001")*y)
    assert real<38
    assert F(".601")/log_pair(F(2))[0]+3/exp_lo(F(".36")*T)<1
    print("dyadic square sum",float(y),"coefficient",float(real))

def major():
    # The same choices cover 22<=A0<=26.
    B1=250
    B2=1600
    D1=800
    P=4000
    C=32
    A=26
    raw=19*A+22
    assert raw+4*C+10-3*B1<=-90
    p=max(-2*D1+4*C+8+B1,-1600+2*C+3,4*C+3*B2-2*P)
    assert p<-1100
    assert p+raw+B1+2+2*(3*A+24)<-100
    assert P+6*A+80+1000<6000
    assert F("1.05")*(2*D1+3)<1700
    assert F(".66")**3/(134*F("1.02")**2)>F(1,500)
    assert 20/exp_lo(F(".64")*T)+F(1700,2*10**6)<F(1,1000)
    # effective_primes direct §4 for the actual h_i scale.
    assert F(".00002")*exp_lo(T/3)>13000*920*T*F("4.68")
    assert (T+2)<F("4.68")**3
    assert F(".00002")*exp_lo(F(".365")*T)/(F("1.27")*T)**2>40000*T
    assert 4*T*T<800*exp_lo(T/6)
    assert F(".00002")*exp_lo(T)>10**7*T
    print("major: A0=26 raw, tail power, inner combined",raw,raw+4*C+10-3*B1,p+raw+B1+2+2*(3*A+24))

def frequencies():
    # With the large-end divisor weight; constants also apply without it.
    assert 10**5*101*730*64*4*10**7<10**21
    assert 10**21<exp_lo(T/2)
    assert F(".0000005")*exp_lo(T)*F(2,3)>2000*T
    assert F(".00000025")*exp_lo(T)*F(2,3)>6000*F(".694")+1000*T
    assert 10**30*T*80*11**16<exp_lo(F("1.2")*T)
    assert 50*F("2.303")+2*T<F(7)*T
    assert 3*2*10**13/exp_lo(F(".508")*T)<F("5e-9")
    assert (6*F(2*10**7)*F("1e-18"))**5*3000**2<F("3e-9")**5
    assert F(".09")*F("5e-9")<F("5e-10")
    print("common denominator tail and exceptional charges OK")

def budget():
    # A, success threshold, per-theta fee, Z+, E-D-2b at 100.4 and 110.4
    table=[
        (450,".001",".003",False,"3.056","2.993"),
        (450,".0001",".002",False,"3.064","3.001"),
        (450,".00005",".0015",False,"3.070","3.006"),
        (450,".00003",".0007",False,"3.085","3.020"),
        (450,".00001",".003",True,"3.056","2.993"),
        (450,".000001",".0015",True,"3.070","3.006"),
        (3000,".001",".001",False,"3.097","3.030"),
        (3000,".0005",".0007",False,"3.104","3.037"),
        (3000,".0003",".0002",False,"3.129","3.060"),
        (3000,".00001",".001",True,"3.097","3.030"),
        (3000,".000005",".0007",True,"3.104","3.037"),
    ]
    for A,prob,fee,extra,r0,r1 in table:
        theta,c=map(F,(prob,fee))
        s=F("1e-19") if A==3000 else F("8e-20")
        C,z=((212,F("6e-10")) if extra else (2350,F("6e-9")))
        small=(F(".00130") if A==3000 else F(".00020"))
        y=(F(".999")*F(".00395")-small-c-F("1e-7"))*theta-z
        assert y>0 and y*y>C*C*A*s*theta
        margin=y-up_sqrt(C*C*A*s*theta,10**20)
        assert margin>F("1e-10"),margin
        for t,p in [(T,F(r0)),(F("110.4"),F(r1))]:
            log_k=up_log(201*t)
            C2=(F("1.001")*38*100*14*log_k)**2*F("1.001")*F(".615")*A/rho
            assert C2<c*c*exp_lo((p-F("2.36"))*t,250),(A,prob,t,p)
        print(A,prob,"Z+" if extra else "direct",r0,r1,"surplus",float(margin))
if __name__=="__main__":
    if not __debug__:raise RuntimeError("Run without -O")
    prefilter()
    amplitudes()
    major()
    frequencies()
    budget()
