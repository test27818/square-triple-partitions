"""Finite certificate for the one-column t=100.4 construction, 84."""
from fractions import Fraction as F
from math import prod
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'analytic'))
from mode_check import em,ep

t0 = F('100.4')
d = F('.065')
start = F('10.83')
n = 344
gate = 190
gap = 100
scale = 1000
spare = 464
rank_cap = 20
B = 600
DEN = 10**8
a = lambda i: (start+(i-1)*d)/t0
w = lambda i: F('.3043')-a(i)/2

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
        g=F('.33')-a(j)
        subtotal=0
        for h,mass in enumerate(M):
            # The suffix has weight >= h*w(j-13); include the anchor exactly once.
            x=(C-(alpha+F(h+1,2))*g-w(j)-h*w(j-13))/(1+g/(2*w(1)))
            cut=max(0,(B*x).__ceil__())
            assert cut<=goal
            subtotal+=mass*parts[cut]
        total+=p*q**(n-j)*DEN**(j-gate)*subtotal
    return F(total,Z*norm*DEN**top)



def check():
    assert a(n)<F('.33') and a(gate)>F('.23')
    assert em(start)>500*t0 and em(a(gate)*t0)>10**8*t0
    assert n<4*t0 and 10/em(start)<F('.0002')
    assert 1/(em((gap-2)*d)*(em(d)-1)) < F('.026')
    assert em(-11*d)*scale>spare and ep(-12*d)*scale<spare
    assert w(n)>F('.139') and w(1)<F('.251')
    g=F('.33')-a(gate)
    assert 24*w(1)+11*g<F('7.19')<52*w(n)
    p=6293254
    for ex in (em,ep):
        assert abs(1-ex(-d)-F(p,DEN))<F('5e-9')
    assert 11/em(start)+F('5e-9')<F(p,DEN)-F(1,16)
    assert 16*(11*ep(d)/((em(d)-1)*em(start))+n*F('5e-9'))<F('.06')
    assert em(F('-.06'))>F('.94')
    prob=F('.94')*(1-failure(p,'7.19',-1))
    assert prob>F('.0003')
    assert ep(d)<F('1.105')
    assert 2*(ep(d)+F('.49'))<F('.319')*10
    vm=F('.0648')
    assert 10*ep(d)/vm < em(2*((F('.335')-F('.3043'))*t0-F('.5')))
    assert 385000**2<10*vm*em(F('26.2'))
    E=F('7.19')-F('.17')-F('13.1')/t0-2
    delta=E-F('1.487')-344*F('.0652')/t0
    assert E>F('4.88') and delta>F('3.17')
    term=(F('.999')*F('.00395')-F('.00130')-F('.0002'))*F('.0003')
    assert (term-F('6e-9')-F('1e-10'))**2>2350**2*F('3e-16')*F('.0003')
    print('success, units 1e-10',(prob*10**10).__floor__())
    print('combined E',E,'delta',delta)
if __name__=='__main__':check()

