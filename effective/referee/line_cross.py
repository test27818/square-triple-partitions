"""Exact scale checks for line_cross.md and the 81 interface."""
from fractions import Fraction as F
from math import factorial,gcd
from sparse120 import log_pair,exp_lo
o=F(1)
def lp(z):
    return log_pair(z)[1]
def examples():
    # A few CRT checks, including p | (v,B), overlapping powers.
    for u,v,A,B in [(17,9,1,3),(35,24,5,6),(37,12,1,6),
                    (91,36,13,6),(11,17,11,1),(5,21,1,21)]:
        assert u%A==0 and gcd(u,v)==gcd(u,B)==gcd(v,A)==gcd(A,B)==1
        c=(-pow(v,-1,u))%u
        d=(v*c+1)//u
        r=c*pow(u,-1,B)%B
        assert 0<d<v and 0<=c<u
        assert (u//A*(d-r*v)-pow(A,-1,v*B))%(v*B)==0
        if B>1:assert (u//A*(d-(r+1)*v)-pow(A,-1,v*B))%(v*B)!=0
        assert F(d,v)-F(c,u)==F(1,u*v)
def originals():
    assert F(3,4*88)<F(".009") and F(1,4*88)<F(".003")
    assert 88*90 < F(".01")*exp_lo(F(".2")*88)
    assert F(".233")/4-F(".0321")*F(".767")>F(".0336")
    assert F(".333")*F(".233")-F(".0428")*F(".767")>F(".0447")
    assert F(".333")*F(".233")>F(".07758")
    for H,x0,x1,e in [(100,".02001",".0321",".0335"),(75,".02668",".0429",".0446"),(41,".04880",".0762",".0775")]:
        z=F(x0)
        w=F("1.559") if H==41 else F("1.602")
        assert z*w+500*80*z/(3*10**11)<F(x1)
        assert F(x1)+F(".0003")+F(".0009")<F(e)
        assert 94**2 < (F("9.45") if H==100 else F("14.87"))**2*(H-1)
    assert lp(F(100))+F(".105")<F(".053")*90
    assert 100*16**(160)*2**70<exp_lo(233)*exp_lo(233)*exp_lo(233)*exp_lo(233)
    assert lp(F(16))*160+31*80+361*90<500*10*90
    print("original rectangles and grids OK")
def rectangles():
    a=F(".75")
    assert (a-1)/2==F("-.125")
    for den,w,zmax,power in [(36,F(".05556"),F(".0891"),F(".0914")),
                               (10,F(".20001"),F(".3206"),F(".3328"))]:
        assert w-2*o/den>2/exp_lo(64)
        assert F("1.602")*w<F(".0891") if den==36 else F("1.602")*w<F(".3206")
        z=80*w/(10**8)
        assert F("1.602")*w+500*z<zmax
        assert 2*z/100<F("1e-8")
        if den==36:
            e=F(".125")-F(".375")*zmax
        else:
            e=min(F(".333"),F(".666")-a*F(".334"))
        assert e>power+F(".0001")
        assert zmax+F(".0003")+400*w/(10**8)<power-F(".001")
        assert (510+1+40)*z<F(".00009")
        assert F(".3333334")+F("40.001")*w/(10**8*100)<F(".334")
        print("denom",den,"log mass / L",float(F("1.602")*w+500*z),"raw exponent",float(e))
    assert 24*8*9*48<10**6
    assert 17*8/F(".04")==3400
    assert 4*3400<118**2
    assert 119**2<40**2*9 and 119**2<21**2*35
    assert 46*10**4*11<exp_lo(F(16))
    assert 10-2-(16+40)*o/100>7
def transfer81():
    assert lp(F("40"))<8
    assert F(".28")-lp(F(36)*F("1.111"))/100>F(".20")
    assert 80*lp(F(25))<F("2.58")*100
    assert 2*lp(F(25))/100+F(31,100)+F("8.5")<9
    assert 80+64+84+F("5.16")+F("1.11")-250<-15
    assert 64+F("2.58")+F(".04")-F(".229")*500<-47
    assert 64+F(".56")+F(".05")-F(".54")*500<-200
    assert 2*35+3*28+10+F("5.16")+F(".49")-250<-70
    assert F(".4")+F(".18")+10*(F(".017")-F(".10"))<0
    assert F(".2")*80<20
    z=F("100.4")
    low=F(".335")-((lp(F(10)/F(".0648"))+F(".065"))/2+F(".51"))/z
    assert low>F(".304")
    for d in (10,36,41,75,100,1800):
        w=F(".335")-((lp(F(d)/F(".0648"))+F(".065"))/2+F(".51"))/z
        print("t=100.4, b<=.330, d=.065: denom",d,"raw w0",float(w))
if __name__=="__main__":
    if not __debug__:raise RuntimeError("Run without -O")
    examples()
    originals()
    rectangles()
    transfer81()
