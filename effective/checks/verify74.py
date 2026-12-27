"""Deterministic rational bounds for the two adaptive decisions in 74.

Uses ordinary integer arithmetic only. All finite probabilities below are
with respect to explicitly enumerated independent Bernoulli coordinates.
Run python -B checks/verify74.py from square-triples.
"""
from fractions import Fraction as F
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'analytic'))
from mode_check import em, ep

t0 = F('140.4')
d = F('.105')
start = F('13.24')
n = 356
gate = 215
gap = 60
scale = 1000
spare = 469
rank_cap = 20
B = 600
DEN = 10**8
a = lambda i: (start+(i-1)*d)/t0
w = lambda i: F('.28125')-a(i)/2

def constants():
    assert ep(F('.4')) < F('1.5')
    assert a(n) < F('.36') and a(gate) > F('.19')
    assert em(start) > 4000*t0
    assert em(a(gate)*t0) > 22*10**12*t0
    assert 1/(em((gap-2)*d)*(em(d)-1)) < F('.021')
    assert em(-7*d)*scale > spare
    assert ep(-8*d)*scale < spare
    assert w(n)>F('.101') and w(1)<F('.235')
    # The score is increasing at each tested hit for fixed highest index.
    g = F('.36')-a(gate)
    assert 10*w(1)+6*g < F('5.08') < 51*w(n)
    assert 10*w(1)+4*g < F('7.22') < 72*w(n)
    # Uniform comparison with a rational Bernoulli law on the full string.
    for copies,p in ((1,9967548),(2,18941575)):
        assert abs(1-em(-copies*d)-F(p,DEN))<F('5e-9')
        assert abs(1-ep(-copies*d)-F(p,DEN))<F('5e-9')
    assert 11*(21*ep(d)/((em(d)-1)*em(start))+n*F('5e-9')) < F('.0042')
    assert ep(F('.0042'))<F('1.005') and em(F('-.0042'))>F('.995')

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
            # The suffix has weight >= h*w(j-9); include the anchor exactly once.
            x=(C-(alpha+F(h+1,2))*g-w(j)-h*w(j-9))/(1+g/(2*w(1)))
            cut=max(0,(B*x).__ceil__())
            assert cut<=goal
            subtotal+=mass*parts[cut]
        total+=p*q**(n-j)*DEN**(j-gate)*subtotal
    return F(total,Z*norm*DEN**top)

if __name__=='__main__':
    constants()
    H=F('1.005')*failure(18941575,'5.08',1)
    S=F('.995')*(1-failure(9967548,'7.22',-1))
    print('high failure upper, units 1e-12',(H*10**12).__ceil__())
    print('sparse success lower, units 1e-9',(S*10**9).__floor__())
    assert H<F('1.45e-7')
    assert S>F('.075')

