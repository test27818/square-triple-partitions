"""Rational certification of 76. The recurrence bounds failure from above."""
from fractions import Fraction as F
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'analytic'))
from mode_check import em, ep

t0 = F('120')
d = F('.105')
start = F('13.13')
n = 287
gate = 215
gap = 60
scale = 1000
spare = 469
rank_cap = 20
B = 600
DEN = 10**8
a = lambda i: (start+(i-1)*d)/t0
w = lambda i: F('.2745')-a(i)/2

def constants():
    assert em(start) > 500000 and em(start)>4000*t0
    assert a(n)<F('.36') and a(gate)>F('.19')
    assert em(a(gate)*t0)>22*10**12*t0
    assert F('.0945')<w(n)<w(1)<F('.221')
    assert 24*w(1)<F('5.31')<57*w(n)
    assert 1/(em((gap-2)*d)*(em(d)-1)) < F('.021')
    assert em(-7*d)*scale > spare and ep(-8*d)*scale < spare
    for copies,p in ((1,9967548),(2,18941575)):
        for ex in (em,ep):
            assert abs(1-ex(-copies*d)-F(p,DEN)) < F('5e-9')
    assert 11*(21*ep(d)/((em(d)-1)*em(start))+n*F('5e-9')) < F('.0048')
    assert ep(F('.0048')) < F('1.005') and em(F('-.0048'))>F('.995')

def suffix(p):
    """Exact histogram of the number of affordable occupied positions.
    Denominator DEN**51, as charges at offsets 59,58,...,9 are tested.
    """
    q = DEN-p
    state = {(0,0):1}
    for i in range(gap-1,8,-1):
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
    norm=DEN**(gap-9)
    assert sum(M)==norm
    return M,norm

def failure(p,C):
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
        subtotal=0
        for h,mass in enumerate(M):
            # The suffix has weight >= h*w(j-9); anchor weight is not used.
            x=C-h*w(j-9)
            cut=max(0,(B*x).__ceil__())
            assert cut<=goal
            subtotal+=mass*parts[cut]
        total+=p*q**(n-j)*DEN**(j-gate)*subtotal
    return F(total,Z*norm*DEN**top)


if __name__=='__main__':
    constants()
    a0=F('.995')*(1-failure(9967548,'5.31'))
    eps0=F('1.005')*failure(18941575,'5.31')
    print('a lower, units 1e-9',(a0*10**9).__floor__())
    print('epsilon upper, units 1e-9',(eps0*10**9).__ceil__())
    a0_min=F('.08')
    eps_max=F('.004')
    assert a0 > a0_min and eps0 < eps_max
    c0=1-2*eps_max/a0_min
    assert c0==F('.9') and a0_min**2*c0*180>1
    assert c0*180>12**2
    print('conditional multiplier lower^2 >= .90, upper^2 < 180')

