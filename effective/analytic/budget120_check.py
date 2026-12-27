"""Only rational bookkeeping for short120, free120 and budget120. No search."""
from fractions import Fraction as F
from math import factorial

def exp_bounds(x):
    """Enclose exp(x) by the positive Taylor series, 0 <= x <= 160."""
    x=F(x)
    assert 0<=x<=160
    n=int(x*2)+80
    lo=sum(x**j/factorial(j) for j in range(n+1))
    return lo,lo+x**(n+1)/factorial(n+1)/(1-x/(n+2))

def lo(x):
    return exp_bounds(F(x))[0]

def hi(x):
    return exp_bounds(F(x))[1]

def prime_budget():
    assert lo(56) > 10**24
    assert lo("17.155")>2*10**5*141 and lo("2.843")>F("17.155")
    assert 3*F("17.155")+4*F("2.843")<F("62.84")
    assert lo("23.1")>10**6*10630 and lo("3.14")>F("23.1")
    assert 3*F("23.1")+4*F("3.14")<83
    # t <=126 uses h<=t-63, t>=126 uses h<=t/2
    assert lo(F(".66")*126-63)>3*(F(".68")*126)**2*42*126
    assert lo(F(".25")*120)>10*(F("1.5")*120)**2*20000*120
    assert 3600*(1+12*126)*(1+F(".68")*126)<F(".07")*lo(F(".68")*126-63)
    assert 3*hi(2+F(8,56))<26
    bw=26*(1+56)**2
    assert bw*10**24*17**21 < lo(F("2.275")*56)
    assert 2*bw*bw*17**21 < lo(F("1.525")*56)
    assert 24*70*4 < lo(F(".35")*56)
    assert 10**23<lo(120)
    assert 10**13<lo(63)
    assert 8*(2+F("1.25")*56)<F(".002")*lo(14)
    assert 120*(2+F("1.25")*56)<F(".01")*lo(14)
    assert 2*10**12*(1+F("1.25")*70)<F(".001")*lo(63)
    assert 10**8*150000 < lo(60)/2
    print("prime and frequency thresholds passed")

def scalar_budget():
    eps=F(1,10**24)
    assert F("1.001")*(F(".25")+F("5.93"))<F("6.2")
    assert lo("5.93") > F(".75")/(F(".002")-eps)
    assert F("1.03")*F("6.2")*F(".02")/(1-F("1.01")**(-2))<7
    assert F(".178")**2>F(".25")**2/2+eps
    assert F(".089") + F(".063")<F(".16")
    assert 10+7*23+44<=235
    theta=F(".25")-2*eps
    assert 2*theta > F(".499")
    assert F(1,1)/theta<F("4.01")
    assert F("4.01")*23+11<=105
    assert F(".25")*(105+11)+3<=33
    assert F(".25")*(F("5.01")+1)<F("1.51")
    rem=F(".125")-6*eps-7*F(".002")
    assert rem>F(".1109")
    assert 2*7*F("12.51")/rem<1600
    assert 1+2*7*F(".572")/rem<75
    assert 2*7*268/rem<36000
    assert 2*F(4,3)/rem<F("24.1")
    c=F(".3084")
    a=F(".2818")
    assert F("3.1415")**2/32>c>a*(1+a/3)
    assert 8/(a*c)+4/(3*c)<F("9.82")**2
    assert 6/(a*c)+4/(3*c)<2*F("9.82")*F("3.75")
    assert 1/(a*c)+1/(3*c)<F("3.75")**2
    assert (F("9.82")/F(".33")+1)*F("4.02")<124
    assert F("3.75")/F(".33")+2<14
    assert (124+14)*11+1<1600
    assert F(".5")*(75+2+1)<=39
    assert F(".25")*(75+2+1)+124<=144
    assert F(".25")*75+F(".75")*2+F(".25")+14<=35
    assert 36000+75*12+2*18+1600+12<=39000
    for weight,coeff in [(12,1600),(3,39),(1,144),(5,35)]:
        assert coeff<9300*F(".499")*weight/32
    assert 9300+F(77,3)<9326
    assert 9326+3*F("24.1")<9400
    assert 9300*112+F(77,3)*111+39000<=1084000
    assert 9400*13000+1084000==123284000
    print("common budget and walk passed")

def tail_budget():
    T0=341*10**13
    q=F(1,1470)
    rho=F(200,49)
    T=T0*rho**2
    for k in [1,2]:
        u=T0*rho**k
        lower=F(".99")*lo(58)/(2*u)
        G=(hi(58)+1)/(2*u)
        p=F(".501")*q**(k+1)*G+F(1,10**8)*G/(1-q)
        p+=sum((8911*(q/rho)**j+7300*T/u*q**j)/3 for j in range(1,k+1))
        A=8800 if k==2 else 38600
        r=5 if k==2 else 200
        assert p < (F("3.6") if k==2 else 142)
        assert p/F(".99") < r
        assert (F(A+111,3)+p)*2*u/lo(58)<(F(".000023") if k==2 else F(".000024"))
        assert 8800+7300*rho<38600
        upper=9400*(A+3*r)+1084000
        assert upper==({1:369564000,2:83945000}[k])
        assert upper < ({1:549000000,2:134660000}[k]) < lower
        print(k,"rounds: lower",int(lower),"upper",upper,"tail ceiling",int(p*10000+1),"/10000")

if __name__=="__main__":
    prime_budget()
    scalar_budget()
    tail_budget()
