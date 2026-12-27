"""Sparse selection, Schur bound and row surplus in 79. Integer DP only."""
from fractions import Fraction as F
from math import prod
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'analytic'))
from mode_check import em,ep

t0 = F('120.4')
d = F('.065')
start = F('13.09')
n = 466
gate = 280
gap = 100
scale = 1000
spare = 464
rank_cap = 20
B = 600
DEN = 10**8
a = lambda i: (start+(i-1)*d)/t0
w = lambda i: F('.273')-a(i)/2

def constants():
    assert ep(F('.4'))<F('1.5')
    assert a(n)<F('.36') and a(gate)>F('.25')
    assert em(start)>4000*t0 and em(a(gate)*t0)>3*10**11*t0
    assert n<4*t0
    assert 1/(em((gap-2)*d)*(em(d)-1)) < F('.026')
    assert em(-11*d)*scale>spare and ep(-12*d)*scale<spare
    assert w(n)>F('.093') and w(1)<F('.219')
    g=F('.36')-a(gate)
    assert 10*w(1)+4*g<F('7.15')<77*w(n)
    p=6293254
    for ex in (em,ep):
        assert abs(1-ex(-d)-F(p,DEN)) < F('5e-9')
    assert 11/em(start)+F('5e-9') < F(p,DEN)-F(1,16)
    assert 16*(11*ep(d)/((em(d)-1)*em(start))+n*F('5e-9'))<F('.006')
    assert em(F('-.006'))>F('.994')
    assert F('.06503')*n<t0
    assert ep(-F('.06497'))<F('.9372')
    assert 1-3*F('.06497')/4+11*F('.06497')**2/36<F('.96')
    assert F('.9681')**2>F('.9372') and F('.0638')**2>F('.06503')**2*F('.96')
    assert F('1.0319')**n < em(F('.123')*t0)
    assert F('.9372')**n>ep(-F('.26')*t0)
    assert (2*10**4*t0+3)*F('1.068')<em(F('.13')*t0)
    assert 10**6*ep(-F('.45')*t0)+10*ep(-t0)<em(-F('.26')*t0)
    assert 3**n<em(5*t0)

def suffix(p):
    """Exact histogram of the number of affordable occupied positions.
    Denominator DEN**87, as charges at offsets 99,98,...,13 are tested.
    """
    q = DEN-p
    state = {(0,0):1}
    for i in range(gap-1,12,-1):
        v = (scale*ep((1-i)*d)).__ceil__()
        assert v==((scale*em((1-i)*d)).__ceil__())
        nxt = {}
        for (money,hits),mass in state.items():
            key = (money,hits)
            if hits==rank_cap or money+v>spare:
                nxt[key] = nxt.get(key,0)+DEN*mass
                continue
            nxt[key] = nxt.get(key,0)+q*mass
            k = (money+v,hits+1)
            nxt[k] = nxt.get(k,0)+p*mass
        state=nxt
    M=[0]*(rank_cap+1)
    for (money,hits),m in state.items():
        M[hits]+=m
    norm=DEN**(gap-13)
    assert sum(M)==norm
    return M,norm

def failure(p,C,alpha):
    q = DEN-p
    C=F(C)
    M,norm=suffix(p)
    goal=(B*C).__ceil__()
    # The prefix polynomial is rounded UP in units of 10**-27.
    Z=10**27
    P=[Z]+[0]*(goal-1)
    top=n-gate+1
    total=q**top*Z*norm
    for j in range(gap+1,n+1):
        k=(B*w(j-gap)).__floor__()
        assert k>0
        for u in range(goal-1,k-1,-1):
            P[u]=(P[u]*q+P[u-k]*p+DEN-1)//DEN
        for u in range(k):
            P[u]=(P[u]*q+DEN-1)//DEN
        if j<gate:
            continue
        parts=[0]
        for z in P:
            parts.append(parts[-1]+z)
        g=F('.36')-a(j)
        subtotal=0
        for h,mass in enumerate(M):
            # The suffix has weight >= h*w(j-13); include the anchor exactly once.
            x=(C-(alpha+F(h+1,2))*g-w(j)-h*w(j-13))/(1+g/(2*w(1)))
            cut=max(0,(B*x).__ceil__())
            assert cut<=goal
            subtotal+=mass*parts[cut]
        total+=p*q**(n-j)*DEN**(j-gate)*subtotal
    return F(total,Z*norm*DEN**top)


def arithmetic():
    t=t0
    V=F('.0027')
    assert F('1.001')*(2*F('2.31')+7*F('.70')+(1/V-F('.99'))/20)<F('28.2')
    assert em(F('.694'))>2
    inner=91*120*4*F(3,2)**15*F(4,3)**7*F(5,4)**14
    assert inner<em((F('1.4')-F('.694')*F('1.16'))*t-F('28.2')-20)
    assert 201*t<em(11)
    q=F('4e-12')
    A=450
    tau=F('8e-20')*A
    E=F('7.15')-F('.14')-13/t-2
    C2=(30*82*25*100*12*11)**2*2*F('.615')*A/q
    assert C2*10**14 < em((E-F('2.36')-F('.246')-F('1.4'))*t)
    T=F('.00115')
    surplus=F('.999')*F('.0038')*T-(F('.15')*F('2e-6')*A+7*tau/q)*T-F('2.1e-6')
    assert surplus>0 and (surplus-F('1e-7'))>0
    assert (surplus-F('1e-7'))**2>8000**2*tau*T
    print('moment exponent',E,'total remainder < 1e-7, average surplus > 1e-7')

if __name__=='__main__':
    constants()
    arithmetic()
    prob=F('.994')*(1-failure(6293254,'7.15',-1))
    print('single-column success lower, units 1e-10',(prob*10**10).__floor__())
    assert prob>F('.00115')

