"""Independent check of 82. Exact cumulative counts and backward affordability."""
from fractions import Fraction as F
from math import factorial
from sparse120 import exp_lo

D=10**5
one=F(1)
t=F("100.4")
d=F(".08")
G=2865
B=466
p=7669

def exp_pair(v):
    assert isinstance(v,F)
    if v<0:
        l,h=exp_pair(-v)
        return 1/h,1/l
    assert v < 40
    v0=exp_lo(v,120)
    return v0,v0+v**121/factorial(121)/(1-v/122)
def lower(v):
    return exp_pair(v)[0]
def upper(v):
    return exp_pair(v)[1]
def a(i):
    return (F("10.83")+(i-1)*d)/t
def w(i):
    return F(".2904")-a(i)/2
def digits(i):
    return int(500*w(i))
def ceil(v):
    return -((-v.numerator)//v.denominator)
def charge(s):
    if s>=80:
        return 0
    lo,hi=exp_pair((1-s)*d)
    c=ceil(1000*lo)
    assert c==ceil(1000*hi)
    return c
C=[None]+[charge(s) for s in range(1,80)]
def scalar():
    assert F(".28")<a(220)<a(292)<F(".34")
    assert lower(a(220)*t)>2*10**10*t
    assert lower(a(1)*t)>500*t and F(10)/lower(a(1)*t)<F(".0002")
    assert F(".1204")<w(292)<w(1)<F(".237")
    assert 24*w(1)<F("5.73")<48*w(292)
    assert F("5.73")+w(292)>F("5.85")
    for n,z in [(1,p),(2,14751)]:
        assert one-1/lower(n*F(".0798"))>F(z,D)
    assert lower(78*d)*(lower(d)-1)*F(".024")>1
    assert F(".024")+F(B,1000)<=F(".49")
    assert C[10]>B>=C[11] and all(x>=y for x,y in zip(C[1:],C[2:]))
    assert digits(232)==72
    assert sum(C[43:])==448<=B
    assert sum(C[41:60])<=B<sum(C[40:60])
    assert sum(w(i) for i in range(233,252))<F("2.67")
    assert (F("5.73")-F("2.67"))*500==1530
    assert F(75)*upper(d)/F(".0798")<lower(2*((F(".33")-F(".2904"))*t-F(".51")))
    print("bands, pricing, row parameters OK")

def tails(hit):
    """P(at least h affordable hits from s down to 11), all remaining budgets."""
    q=D-hit
    m=[[1]*(B+1)]+[[0]*(B+1) for _ in range(20)]
    scale=1
    for s in range(11,80):
        cost=C[s]
        assert cost<=B
        scale*=D
        nxt=[[scale]*(B+1)]
        for h in range(1,21):
            missed,used=m[h],m[h-1]
            nxt.append([0]*cost+[q*missed[b]+hit*used[b-cost] for b in range(cost,B+1)])
        m=nxt
    mass=[r[B] for r in m]+[0]
    out=[a-b for a,b in zip(mass,mass[1:])]
    assert min(out)>=0 and sum(out)==D**69
    return out

def update(n,i,hit,den=D):
    """n[u] counts outcomes whose score is strictly below u."""
    k=digits(i)
    q=den-hit
    return [q*v for v in n[:k]]+[q*y+hit*x for x,y in zip(n,n[k:])]

def failure(hit):
    q=D-hit
    cnt=q**73 * D**219
    n=[0]+[1]*G
    m=tails(hit)
    for i in range(1,213):
        n=update(n,i,hit)
        j=i+80
        if j>=220:
            # i prefix digits, 69 charged ones, 10 unscanned, one anchor.
            cut=[max(0,ceil(G-500*h*w(j-11))) for h in range(21)]
            cnt+=q**(292-j)*hit*D**10*sum(m[h]*n[u] for h,u in enumerate(cut))
    assert cnt < D**292
    return F(cnt,D**292)

def tables():
    # Arrays indexed by k. A margin 10^-17 dominates all 10^-24 rounding.
    empty=[0]+[1]*G
    n=empty[:]
    anchor=one-F(D-p,D)**18
    left=[0]*26
    success=[0]*26
    eps=F(1,10**17)
    for k in range(232,-1,-1):
        if k<=25:
            s=anchor*(one-F(n[G-72*k],D**(232-k)))
            success[k]=F(int(10**7*(s-eps)),10**7)
        if k:
            n=update(n,k,p)
    for k in range(26):
        left[k]=(F(n[72*k],D**232)+eps if k else F(0))
    assert all(u<=v for u,v in zip(left,left[1:]))
    return left,success

def quantiles(left,probs,minimum,eps,steps=1000,stop=460,charge_round=True):
    probs=[max(minimum,v) for v in probs]
    slack=F(1)
    product=F(1)
    for i in range(1,stop+1):
        l=F(i-1,steps)
        r=F(i,steps)
        q=max(v for t,v in zip(left,probs) if t<=l)
        if l:
            q=max(q,one-eps/l)
        q=F(int(q*10**7),10**7)
        slack=min(slack,q-r)
        assert q>r
        product*= (q-l)/(q-r)
        if charge_round:
            product=F(ceil(10**16*product),10**16)
    s=F(stop,steps)
    assert s*s>eps
    bound=(1-s)**2*s/(s*s-eps)*product**2
    pairs=[]
    for k in range(11):
        t=max(k,(1530-72*(k+1))//72)
        pairs.append((probs[k]*probs[t],k,t))
    lp,k,t=min(pairs)
    z=bound/lp
    print("gap",float(slack),"F-ratio",float(product),"M^2",float(bound),
          "r-pair",float(lp),"cells",k,t,"leaf",float(z),"single^2",float(bound/minimum**2))
    return slack,product,bound,lp,z
def check():
    scalar()
    lo=1-failure(p)
    hi=failure(14751)
    assert 2865*232<10**7
    err=F(1,10**20)
    assert lo-err>F(".006125")
    assert hi+err<F(".114198")
    print("single success, joint failure outward at 1e-14",
          int(10**14*(lo-err)),ceil(10**14*(hi+err)))
    l,r=tables()
    a=F(".0055")
    gap,ratio,m2,r2,leaf=quantiles(l,r,a,F(".12"))
    assert gap>=F(".0045") and ratio<F("15.375") and m2<350
    assert r2>F(".00170") and leaf<210000 and m2/a**2<4000**2 and m2<19**2
    print("independent 82 OK")
    return l,r
if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions")
    check()
