"""Extra rational checks for sparse_halfpermille.md. No optimization."""
from fractions import Fraction as F
from math import prod
from sparse120 import primes,log_pair,exp_lo
o=F(1)
T=120
eta=F(".0002")
v=F(".00270")
rho=F("4e-12")
def lp(x):
    return log_pair(x)[1]
def screen():
    z0=prod((T-F("9.8"))/(F("1.16")*T-j) for j in range(29))
    assert 29<=40 and F("1.16")*F("9.8")<14
    cost=F("1.002")*(z0+F(".059012")+F(".001591"))
    assert cost<F(".088")
    row=prod(F(z) for z in ".96 .157 .920 .499 .735 .494 .177 .998".split())*(1-cost-F(".01"))
    assert row>F(".00395")
    print("screen",float(cost),"row",float(row))
def schur():
    weights=(F(8,3),F(15,4),F(5))
    counts=(10,7,14)
    volumes=map(F,["2.31",".70",".70"])
    euler=F("1.001")*(sum((a-1)*b for a,b in zip(weights,volumes))+(1/v-F(".99"))/20)
    forward=lp(1+20*v)/v+5*lp(F(3,2))+sum(c*lp(a/(a-1)) for c,a in zip(counts,weights))
    schurpower=F("1.16")*lp(F(2))+(lp(91*60*F(4))+euler+forward)/T
    assert schurpower<F("1.376")
    assert 24+24+12==60 and 1+1/(20*v)<20
    assert F(".901")**3*exp_lo(F(".313"))>1
    assert F("1.053")**3<exp_lo(F(".155"))
    assert exp_lo((F(".45")-F(".313"))*T)>10**6+1
    assert 2*(2*10**4*T+2)<exp_lo(F(".14")*T)
    print("euler",float(euler),"forward",float(forward),"D",float(schurpower))
def large():
    M=30030
    assert M==2*3*5*7*11*13
    assert F(M*10**336,1)/F("8.4")**400<F("1e-28")
    assert 2*F("1e-64")<F(".001")*F("1e-60")
    assert F("1.001")*F("1.415")*F("1.9")*eta*(7000*55+F("7.5")*F(".36")*71/eta)<730
    def euler(p):
        return 1+((o-F(1,p))**(-2)-1)/p
    assert all(euler(p)<=F(p,p-1) for p in primes() if p<=13)
    tau=prod(euler(p) for p in primes() if p>13)/(1-F(3,200))
    assert tau<F("1.05")
    assert (3*F("1.001")*730/2)**2*F("1.03")*F("8.4")*F("1.05")/2<2350**2
    assert F("1.02")*F("1.001")<F("1.03")
    assert (3*F("1.001")*730/2)**2*F("1.03")*10<3600**2
    assert 3600**2*F("1e-3")<2350**2
    assert F("1.02")*F(".615")*F("8.4")<F("5.3")
    assert F(".15")*F("2e-6")*3000+F("5.3")*F("3e-16")/rho<=F(".00130")
    print("Euler tail",float(tau),"large end coefficient <= 2350")
def finish():
    # Tiny set ordinary and exceptional terms, and the larger-set exception.
    assert F(10**8)**10*F(3000)**4*F("1e-60")**3<F("2.5e-9")**10
    assert F(10**10)**10*(F(".615")*3000/rho)**9*F("1e-60")**8<F("1e-20")**10
    assert 10**14<exp_lo(60)/10**12
    assert 6*F("2.5e-9")+F("1e-9")+F("1e-7")<F("1.4e-7")
    for t,rate in [(120,F("3.27")),(140,F("3.13"))]:
        c2=(30*82*25*100*12*11)**2*F(2)*F(".615")*3000/rho
        assert c2<exp_lo((rate-F("2.36"))*t,300)*F("1e-14")
    for theta,excess in [(F(".0005"),F("1.4e-7")),(F(".001"),F("8e-7"))]:
        a=F(".89")*(F(".00395")*theta-F("1e-9"))-F(".00130")*theta-excess
        assert a>0 and a*a>2350**2*F("3e-16")*theta
        print("theta",float(theta),"fixed losses",float(excess),"OK")
    for t,rate in [(120,F("3.23")),(140,F("3.11"))]:
        c2=(30*82*25*100*12*11)**2*F(2)*F(".615")*3000/rho
        assert c2<exp_lo((rate-F("2.36"))*t,300)*F("7e-7")**2

def modes():
    # Non-uniform bands. 1-.75v+11v^2/36 <= exp(-.70v), v<=.4.
    u=F(".4")
    assert F(".05")-(F(11,36)-F(".70")**2/2)*u-F(".70")**3*u*u/6>0
    assert exp_lo(F(".09")*120+12)>10**6+1
    assert exp_lo(F(".99"))<3 and exp_lo(9)>4000
    assert exp_lo(F(".0531"))**2*F(".9002")**2>F(".901")
    assert exp_lo(F(".0168"))**2*F(".0996")**2>F(".93")*F(".10502")**2
    for T,D,r120,r140 in [(".0005",".0002","3.132","3.022"),
                            (".001",".0007","3.111","3.004"),
                            (".02",".0018","3.096","2.990"),
                            (".06",".00195","3.094","2.989")]:
        U=F(T)
        coeff=F(D)
        x=F(".89")*(F(".00395")*U-F("1e-9"))-F(".00130")*U-coeff*U-F("4e-8")
        assert x>0 and x*x>2350**2*F("3e-16")*U
        for t,power in [(120,F(r120)),(140,F(r140))]:
            c2=(30*82*25*100*12*11*F("1.001"))**2*F(2)*F(".615")*3000/rho
            assert c2<exp_lo((power-F("2.36"))*t,300)*coeff**2,(t,T,power)
        print("proportional mode loss",T,D,r120,r140)
if __name__=="__main__":
    if not __debug__:raise RuntimeError("Run without -O")
    screen()
    schur()
    large()
    finish()
    modes()
