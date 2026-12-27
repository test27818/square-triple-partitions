"""Exact symmetric scaling certificate. All probabilities rounded outwards."""
from fractions import Fraction as F
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'analytic'))
from mode_check import em,ep

t0 = F('100.4')
d = F('.08')
start = F('10.83')
n = 292
gate = 220
gap = 80
scale = 1000
spare = 466
rank_cap = 20
B = 500
DEN = 100000
p_lo = 7669
both_lo = 14751
a = lambda i: (start+(i-1)*d)/t0
w = lambda i: F('.2904')-a(i)/2
goal0=F('5.73')
piv=232

def charge(s):
    if s>=gap:return 0
    v=(scale*ep((1-s)*d)).__ceil__()
    assert v==(scale*em((1-s)*d)).__ceil__()
    return v

def constants():
    assert F('.339') < a(n) < F('.34')
    assert a(gate) > F('.20')
    assert em(start) > 500*t0 and 10/em(start)<F('.0002')
    assert em(a(gate)*t0) > 2*10**10*t0
    assert w(n)>F('.1204') and w(1)<F('.237')
    assert 24*w(1)<goal0<48*w(n)
    assert 1/(em((gap-2)*d)*(em(d)-1)) < F('.024')
    assert charge(10)>spare>=charge(11)
    assert ep(-F('.0798'))<1-F(p_lo,DEN)
    assert ep(-F('.1596'))<1-F(both_lo,DEN)
    assert F(75)*ep(d)/F('.0798')<em(2*((F('.33')-F('.2904'))*t0-F('.51')))
    assert sum(charge(275-i) for i in range(1,piv+1))==448
    assert sum(charge(n-i) for i in range(piv+1,252))<=spare
    assert sum(charge(n-i) for i in range(piv+1,253))>spare
    assert sum(w(i) for i in range(piv+1,252))<F('2.67')
    assert (w(piv)*B).__floor__()==72

def suffix(p):
    """Exact histogram of the number of affordable occupied positions.
    Denominator DEN**69, as charges at offsets 79,78,...,11 are tested.
    """
    q = DEN-p
    state = {(0,0):1}
    for i in range(gap-1,10,-1):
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
    norm=DEN**(gap-11)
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
            # The suffix has weight >= h*w(j-11); anchor weight is not used.
            x=C-h*w(j-11)
            cut=max(0,(B*x).__ceil__())
            assert cut<=goal
            subtotal+=mass*parts[cut]
        total+=p*q**(n-j)*DEN**(j-gate)*subtotal
    return F(total,Z*norm*DEN**top)



def quantiles(row_min,miss):
    p=p_lo
    q=DEN-p
    G=int(goal0*B)
    assert G==goal0*B
    Z=10**24
    P=[Z]+[0]*(G-1)
    anchor=1-F(q,DEN)**18
    prob=[]
    for k in range(piv,-1,-1):
        if k<=25:
            tail=1-F(sum(P[:G-72*k]),Z)
            prob.append(max(F(row_min),F((10**7*anchor*tail).__floor__(),10**7)))
        if k>0:
            off=(w(k)*B).__floor__()
            for u in range(G-1,off-1,-1):
                P[u]=(P[u]*q+P[u-off]*p+DEN-1)//DEN
            for u in range(off):
                P[u]=(P[u]*q+DEN-1)//DEN
    prob.reverse()
    left=[F(sum(P[:72*k]),Z) for k in range(26)]
    s=F('.46')
    steps=1000
    product=F(1)
    slack=1
    for i in range(int(s*steps)):
        low=F(i,steps); high=low+F(1,steps)
        q0=max((p for z,p in zip(left,prob) if z<=low),default=row_min)
        if i:q0=max(q0,1-miss/low)
        q0=F((q0*10**7).__floor__(),10**7)
        assert q0>high
        slack=min(slack,q0-high)
        product=F((10**16*product*(q0-low)/(q0-high)).__ceil__(),10**16)
    norm2=(1-s)**2*s/(s*s-miss)*product**2
    # For a successful pair W(x)+W(y)>3.06, units 1/B, take x to be the smaller.
    zmin=1530
    lowprod=min(prob[k]*prob[max(k,(zmin-72*(k+1))//72)]
                for k in range(11))
    leaf=norm2/lowprod
    print('slack, product, norm^2, minimal product, leaf, single^2',
          float(slack),float(product),float(norm2),float(lowprod),
          float(leaf),float(norm2/row_min**2))
    assert slack>=F('.0045') and product<F('15.375') and norm2<350 and lowprod>F('.00170')
    assert leaf<210000 and norm2/row_min**2<4000**2

if __name__=='__main__':
    constants()
    s=1-failure(p_lo,goal0)
    e=failure(both_lo,goal0)
    print('row success lower and joint failure upper (units 1e-8)',
          (s*10**8).__floor__(),(e*10**8).__ceil__())
    row_min=F('.0055')
    miss=F('.12')
    assert s>F('.006125')>row_min and e<F('.114198')<miss
    quantiles(row_min,miss)

