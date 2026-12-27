"""Rational audit of sparse120.md. No random sampling and no marker search."""
from fractions import Fraction as F
from math import factorial,prod,comb
o=F(1)
def exp_lo(x,n=150):
    assert x>=0
    v=o
    for i in range(n,0,-1):
        v=1+x*v/i
    return v
def log_pair(x):
    assert x>=1
    if x>2:
        k=0
        while x>2:
            x/=2
            k+=1
        a,b=log_pair(x)
        c,d=log_pair(F(2))
        return a+k*c,b+k*d
    y=(x-1)/(x+1)
    a=2*sum(y**j/j for j in range(1,36,2))
    return a,a+2*y**37/(37*(1-y*y))
def primes():
    return [p for p in range(3,201,2) if all(p%d for d in range(3,p,2))]
def screening():
    A=F(".00270")
    assert sum(o/(p*(p-1)) for p in primes())+o/200<F(".28")
    assert log_pair(60/A)[0]-F(".6201")+log_pair(F(2))[0]-F(".28")>F("9.8")
    # Product over p>=5 bounded coefficientwise by exp(sum .12 z^j/5^(j-1)).
    assert F(".28")-o/6<F(".12")
    coeff=[o]
    for k in range(1,7):
        coeff.append(sum(F(".12")*j*coeff[k-j]/5**(j-1) for j in range(1,k+1))/k)
    tail=coeff[6]+sum(coeff[6-j]/(2*3**j) for j in range(1,7))
    assert tail<F(".002")
    z1=F("2.31")**4/(11*10*9*8)+F(".70")**2/(8*7)+F(".70")/15
    assert log_pair(F(10))[1]<F("2.31") and log_pair(F(2))[1]<F(".70")
    assert F("1.16")*F("9.8")<F("19.5")
    row=prod(map(F,[".96",".157",".920",".499",".735",".494",".177",".998"]))
    for t,loss,base in [(140,F(".09"),F(".00395")),(120,F(".112"),F(".0038"))]:
        z0=prod((t-F("9.8"))/(F("1.16")*t-j) for j in range(40))
        total=F("1.002")*(z0+z1+F(".002"))
        assert total<loss
        assert row*(1-loss-F(".01"))>base
        print("screen t",t,"Z0",float(z0),"Z1",float(z1),"Z2",float(tail),
              "combined",float(total),"root",float(row*(1-loss-F(".01"))))

def rough():
    # Euler constant lower via e^-v on [0,1], 1/v trapezoid on [1,2].
    E=exp_lo(o)
    assert 1-o/4+o/18-o/96-1/(2*E)-1/(2*E**2)>F(".54")
    assert F("1.0011")/exp_lo(F(".5399"))<F(".59")
    a=F(".00006")
    eta=F(".0002")
    D=F("1.098")
    G=F("2.995")
    assert log_pair(F(3))[0]>D and log_pair(F(20))[0]>G
    c=F(177000)
    assert (1/(F(".01")*a)-1/(F(".2")*a))/G**2<c
    assert 1*eta+F("1.1")*F(".0121")+F(".60")*F(".4681")<F(".30")
    assert F(".60")*F(".0201")<F(".013")
    assert F(".60")**2*F(".30")+F("1.1")**2*F(".013")<F(".36")**2
    m=F("1.01")**4
    I1=m*(1+1/G)*(1+(4+4*a*c/D)/D)
    I2=m*45*c*c*2*a/(D*D*G)
    assert I1<F("7.5")**2 and I2<7000**2
    assert (F("1.61")**2+4*F("1.61")+2)*F("3.996")<45
    # 1/sqrt(eta)<71, sqrt(.6/eta)<55, sqrt(2)<1.415
    assert 1/eta<71**2 and F(".60")/eta<55**2 and F("1.415")**2>2
    C=F("1.001")*F("1.415")*F("1.9")*eta*(7000*55+F("7.5")*F(".36")*71/eta)
    assert C<750
    assert (3*F("1.001")*750)**2*10*F("1.02")<8000**2
    print("C7 squares",float(I1),float(I2),"C5",float(C))

def local():
    t=120
    elllog=t-F(".406")
    assert log_pair(F("1.5"))[1]<F(".406")
    assert F(".0000006")*exp_lo(elllog)>10**30
    assert 4*10**5<exp_lo(elllog-60)
    assert (t+2)/exp_lo(elllog/10)+F("1.33")*F(".694")/(F(".9")*elllog)<F(".0095")
    e=F(".17")-F(".00054")-F(".00881")-F(".0095")-F(".00007")
    assert e==F(".15108") and e/12-F(".000002")>F(".01255")
    assert F(".01255")-F(".00881")-F(".00270")-F(".00018")-F(".00054")==F(".00032")
    assert exp_lo(F(".64")*t)>10**7*(20*t*t+2)
    assert 20*t*log_pair(F(10*t,3))[0]>10000
    assert exp_lo(5)>3**4 and exp_lo(F(".20")*t)>10**6
    assert exp_lo(F(".12")*120)>320*6*4*120
    assert exp_lo(F(".1")*140)>320*6*4*140
    assert 10**50*F(80)*11**16<exp_lo(120*4)
    print("divisor and inverse, exponent margin .00032")

def major():
    P0=400
    assert P0==100+120+160+20 and 300*P0==120000
    Ds=10**5*(200000+180+30)/F(".00002")
    y=log_pair(Ds)[1]
    assert 3*y+4*log_pair(y)[1]<F("117.79")
    assert F(".00002")*exp_lo(F(".375")*120)/(F("1.25")*120)**2>10**8*120
    assert 620*P0*10**6<F(3*10**11)*F(".83")
    assert 10/exp_lo(F(".64")*120)<F("1e-8")
    assert 4/exp_lo(F(".02")*120)<1
    assert 120000+6*120+80<200000-1000
    assert F(".00003")*exp_lo(120)*2/3>130000*120
    assert (5300*F(".694")+9*F("2.303"))<37*120
    assert 10000*5600<exp_lo(120)/10**6
    low=F("1e10")*10**6
    assert low*2<exp_lo(F(".9")*F("1.25")*120)/10**10
    assert 10**14<exp_lo(F(".4")*F("1.25")*120)/10**7
    assert F(10**10)**10*(F(".615")*3000/F("4e-12"))**9*F("1e-60")**8<F("1e-10")**10
    assert F(10**8)**10*F(3000)**4*F("1e-60")**3<F("1e-7")**10
    print("PNT threshold",float(3*y+4*log_pair(y)[1]),"projection power",300*P0)
def total():
    assert 8000**2*F("3e-16")<F(".000139")**2
    assert F(".15")*F("2e-6")*3000+7*F("3e-16")/F("4e-12")==F(".001425")
    for T,inflation in [(F(".02"),10),(F(".008"),10000)]:
        p=F(".89")*(F(".0038")*T-F(".0001")/inflation)-F(".001425")*T-F(".000002")
        assert p>0 and p*p>F(".000139")**2*T
        print("theta",float(T),"multiplier",inflation,"OK")
def lighter():
    # Markov cutoff for the root coefficient, on sets of size at least L^-32.
    assert log_pair(F(24000))[0]>10
    assert exp_lo(F("1.04"))<3 and log_pair(F(3))[0]>F("1.04")
    assert 2+120*(57-200*log_pair(F(4,3))[0])<0
    # True coefficient and actual dyadic lengths.
    assert F("1.01")*F("1.87")*F(".0002")*(F(181)/F("2.995"))**3/(100*F("1.5")**4)<F(".165")
    assert 36*F(".165")<6 and 6*F(".0103")<F(".25")**2
    assert 128*F(".25")**2*16<12**2
    assert 8*F("1.0005")**2<F("8.01")
    assert F("8.01")*F("10.23")*F(127,128)<82
    for t,T,e,extra in [(140,F(".06"),F(".00005"),F("3.05")),
                        (140,F(".03"),F(".00001"),F("3.07")),
                        (140,F(".02"),F("1e-7"),F("3.13")),
                        (120,F(".02"),F("1e-7"),F("3.27"))]:
        assert log_pair(F(201*t))[1]<11
        C2=(30*82*25*100*12*11)**2*2*F(".615")*3000/F("4e-12")
        assert C2<e**2*exp_lo((extra-F("2.36"))*t,300)
        good=F(".89")*(F(".0038")*T-F(".00001"))-F(".001425")*T-e-F(".000002")
        assert good>0 and good**2>F(".000139")**2*T
    assert F(".66")**3/(134*F("1.02")**2)>F(1,500)
    assert (2*40000+3)*F("1.05")<88000
    assert F(88000,10**8)+F("1e-7")<F(1,1000)
    print("lighter norm, major arc and residual checks OK")
if __name__=="__main__":
    if not __debug__:raise RuntimeError("Run without -O")
    screening()
    rough()
    local()
    major()
    total()
    lighter()
