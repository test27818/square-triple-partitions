"""Independent cumulative-state count for 84 and scalar interface for 85."""
from math import prod, factorial
from fractions import Fraction as F
from sparse120 import exp_lo, log_pair

D=10**8
p=6293254
q=D-p
B=464
g=F(".065")
t0=F("100.4")
goal=F("7.19")
def lo(v):
    return exp_lo(F(v),250)
def hi(v):
    v=F(v)
    assert 0<=v<150
    return lo(v)+v**251/factorial(251)/(1-v/252)
def lp(v):
    return log_pair(F(v))[1]
def ceil(v):
    return -((-v.numerator)//v.denominator)
def coeff(i):
    return (F("10.83")+(i-1)*g)/t0
def weight(i):
    return F(".3043")-coeff(i)/2
def price(i):
    lt=ceil(1000/hi((i-1)*g))
    assert lt==ceil(1000/lo((i-1)*g))
    return lt

def terms():
    assert F(".23")<coeff(190)<coeff(344)<F(".33")
    assert lo("10.83")>500*t0
    assert lo(t0*coeff(190))>10**8*t0
    assert 10/lo("10.83")<F(".0002")
    assert lo(98*g)*(lo(g)-1)*F(".026")>1
    assert price(12)>B>=price(13)
    assert 24*weight(1)+11*(F(".33")-coeff(190))<goal
    assert 52*weight(344)>goal
    for e in (lo,hi):
        assert abs(F(p,D)-1+1/e(g))<F("5e-9")
    assert F(p,D)-11/lo("10.83")-F("5e-9")>F(1,16)
    assert 16*(11/(1-1/lo(g))/lo("10.83")+344*F("5e-9"))<F(".06")
    assert 1/hi(".06")>F(".94")
    assert hi(g)<F("1.105") and 2*(hi(g)+F(".49"))/10<F(".319")
    assert (F(".335")-(lp(10/F(".0648"))/2+g/2+F(".51"))/t0)>F(".3045")
    assert 385000**2<10*F(".0648")*lo("26.2")
    print("gate, rank, widths and ratios checked")

def count84():
    # Reverse dynamic programming for h=1,...,20 affordable hits.
    m=[[1]*(B+1)]+[[0]*(B+1) for _ in range(20)]
    scale=1
    for j in range(13,100):
        c=price(j)
        scale*=D
        M=[[scale]*(B+1)]
        for h in range(1,21):
            M.append([0]*c+[q*m[h][b]+p*m[h-1][b-c] for b in range(c,B+1)])
        m=M
    masses=[x[B] for x in m]+[0]
    A=[x-y for x,y in zip(masses,masses[1:])]
    assert min(A)>=0 and sum(A)==D**87
    # Cumulative counts at score < z. Clip scores at 4314.
    G=int(600*goal)
    assert G==4314
    n=[0]+[1]*G
    success=0
    count=1
    for i in range(1,245):
        j=i+100
        b=int(600*weight(i))
        count*=D
        n=[q*v for v in n[:b]]+[q*y+p*x for x,y in zip(n,n[b:])]
        if j<190:
            continue
        shift=F(".33")-coeff(j)
        for h,M in enumerate(A):
            # n[z] includes all scores strictly below z.
            z=max(0,ceil((goal-weight(j)-h*weight(j-13)-F(h-1,2)*shift)
                           *600/(1+shift/(2*weight(1)))))
            assert z<=G
            # 12 never-scanned digits between j-13 and anchor.
            assert i+87+12+1+344-j==344
            success+=M*(count-n[z])*p*q**(344-j)*D**12
    r=F(success,D**344)
    lower=F(".94")*(r-F(244*G,10**27))
    print("success lower floor 1e-14",int(10**14*lower))
    assert lower>F(".0003391966")
    return lower

def interface(A=3000):
    assert A==3000
    C1=5*lp(F(3,2))+10*lp(F(8,5))+7*lp(F(15,11))+14*lp(F(5,4))+lp("1.054")/F(".0027")
    C2=F("1.001")*(F(5,3)*F("2.31")+F(11,4)*F(".7")+4*F(".7")+(1/F(".0027")-F(".99"))/20)
    assert C1<F("31.502") and C2<F("27.072")
    sch=F("1.16")*lp(2)+(lp(91*60*4)+C1+C2)/t0
    assert sch<F("1.487")
    j0=prod((t0-F("9.8"))/(F("1.16")*t0-i) for i in range(29))
    cost=F("1.002")*(j0+F(".059012")+F(".001591"))
    root=prod(map(F,[".96",".157",".920",".499",".735",".494",".177",".998"]))*(F(".99")-cost)
    assert cost<F(".091860") and root>F(".00395")
    rho=F("4e-12")
    b2=344*F(".0652")/t0
    for k in (F("13.1"),F(16)):
        E=goal-F(".17")-k/t0-2
        delta=E-F("1.487")-b2
        assert delta>(F("3.17") if k<14 else F("3.15"))
        fee2=(F("1.001")*38*14*100*lp(201*t0))**2*F("1.001")*F(".615")*A/rho
        assert fee2<F(".0002")**2*lo((delta-F("2.36"))*t0)
        print("k E delta",float(k),float(E),float(delta))
    small=F(".15")*A*F("2e-6")+F("5.3")*A*F("1e-19")/rho
    assert small<F(".00130")
    assert 7*F("1e-22")<F("5.3e-19") and 3600**2*F("1e-22")<2350**2*F("1e-19")
    assert (3*F("1.001")*730/2)**2*F("1.03")*F("8.4")*F("1.05")/2<2350**2
    assert 3*2*10**13/lo(F(".508")*t0)<F("5e-9")
    assert (6*2*10**7*F("1e-18"))**5*3000**2<F("3e-9")**5
    assert 100*2**5600<lo("100")**40 and F(".0001")*lo(t0)*F(2,3)>4000+8*t0
    theta=F(".0003")
    net=(F(".999")*F(".00395")-F(".00130")-F(".0002"))*theta-2350*F("3e-10")-F("6e-9")
    assert 2350>0 and (F("3e-10"))**2==A*F("1e-19")*theta
    assert net==F("2.2815e-8") and net>F("1e-8")
    print("sieve, Schur, root, net",float(cost),float(sch),float(root),float(net))

def join():
    assert hi(".4")<F(3,2)
    assert 11/lo(49)<F("1e-20") and 1/lo(100)**2+10/lo(50)+F("1e-26")<F("1e-20")
    assert (hi(100)+6)*F(8,3)<lo("100.981")
    assert lo(100)>56*200
    H0=lo("55.1")
    H1=hi("55.1")+1
    assert H1<lo("55.101")
    T=F("1e-19")
    eps=F("1e-20")
    for A,u,R in [(1250,82*10**14,18),(3000,341*10**13,8)]:
        beta=F(".49")
        q=1/(beta*A)
        assert F(".500001")/(beta*u)<(1-F("1e-10"))*A*T
        assert F("1.02")/u<F("1e-13")
        U=2*u/beta
        assert U*100<lo(100)**4 and 9/(A*(beta-F(".02")))<10*q
        B0=2*u*1111/(3*H0)
        B1=2*U*1111/(3*H0)
        assert 1-10*q>F(".24")
        z0=F(".501")*q+2*eps
        z1=q*(z0+B0)/(1-10*q)+2*eps
        m=1-z1-(B1+z1)/F(".24")
        r=F("1.02")*H1*z1/(2*U)
        lower=F(".99")*H0/(2*U)
        upper=9400*(1000+3*R)+1084000
        assert m>F(".99985") and r<R and lower>upper
        assert int(lower)==(12577183 if A==1250 else 30244252)
        print("A, r, mass, upper, lower",A,float(r),float(m),upper,int(lower))
if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions")
    terms()
    count84()
    interface()
    join()
