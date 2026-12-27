"""Quantile Lorenz bounds for 82 and one additional affordable suffix."""
from fractions import Fraction as F
from review82 import D,p,C,G,B,w,digits,ceil,check,update

a=F(".006125")
eps=F(".114198")
def grid(x):
    return ceil(x*10**10)
def low(x):
    return int(x*10**10)
def envelope(left,prob,lam):
    """Upper sum for E[(v(X)v(Y)-lam)_+]. Separate rounding of slopes."""
    scale=10**10
    q0=low(a)
    nodes={0:q0}
    for z,r in zip(left,prob):
        x=grid(z)
        nodes[x]=max(nodes.get(x,0),low(r))
    for i in (16,20,30,40,50,60,70,80):
        nodes[i*10**8]=nodes.get(i*10**8,0)
    A=sorted(nodes)
    rem=F(1)
    H=[]
    prev=0
    for i,x in enumerate(A):
        l=F(x,scale)
        q0=max(q0,nodes[x],low(1-eps/l) if x else 0)
        z=min(q0,A[i+1] if i+1<len(A) else scale)
        assert q0>x
        g=rem*scale/(q0-x)
        assert i==0 or g<=prev
        prev=g
        H.append((grid(g),z-x))
        rem-=g*F(z-x,scale)
        if z==q0:
            break
    assert rem==0
    mass=sum(dx*dy*max(0,x*y-int(lam*scale**2)) for x,dx in H for y,dy in H)
    assert lam*scale**2==int(lam*scale**2)
    c=1-lam*eps-F(mass,scale**4)
    assert c>0
    print("slope count",len(H),"c lower",float(c),"M^2 upper",float(1/c),
          "all-pair upper",float(1/(a*a*c)))
    return c

def extra():
    # Distribution of at least h hits among 233,...,j-11 for each
    # j>=275, conditional on reserving the cost of all i<=232.
    q=D-p
    m=[[1]*(B+1)]+[[0]*(B+1) for _ in range(20)]
    sc=1
    tails=[]
    weight=0
    for s in range(11,60):
        c=C[s]
        sc*=D
        n=[[sc]*(B+1)]
        for h in range(1,21):
            n.append([0]*c+[q*m[h][b]+p*m[h-1][b-c] for b in range(c,B+1)])
        m=n
        j=s+233
        if j<275:
            continue
        money=B-sum(C[s+1:])
        assert money>=0
        t=[row[money] for row in m]+[0]
        assert t[0]==D**(j-243)
        for h in range(21):
            l=(t[h]-t[h+1])*p*q**(292-j)
            assert l>=0
            weight+=l
            tails.append((l,ceil(G-500*w(j-11)*h)))
    assert weight==D**50-q**18*D**32
    P=[0]*85
    n=[0]+[1]*G
    for k in range(232,-1,-1):
        if k<=21:
            for t in range(max(0,4*k-3),4*k+1):
                num=sum(l*n[max(0,x-18*t)] for l,x in tails)
                P[t]=max(a,1-F(num+q**18*D**(264-k), D**(282-k)))
        if k:
            n=update(n,k,p)
    for i in range(1,len(P)):
        P[i]=max(P[i],P[i-1])
    L=[F(n[18*t],D**232) for t in range(85)]
    assert digits(232)==72 and 72==18*4 and 1530==18*85
    lp,k=min((P[k]*P[84-k],k) for k in range(43))
    c=envelope(L,P,F(2))
    print("new row pair",float(lp),"cells",k,84-k,"leaf upper",float(1/(lp*c)))
    assert lp>F(".003447")
    assert c>F(".39177727") and c*lp*741>1
    assert c*a*a*68038>1 and c*F("2.553")>1
def main():
    L,P=check()
    c=envelope(L,P,F(5,4))
    assert c>F(".14043155") and a*a*c*189812>1 and c*F("7.121")>1
    extra()
if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions")
    main()
