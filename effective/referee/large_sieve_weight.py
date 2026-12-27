"""Exact charges for the upper inclusion-exclusion over d on the large column."""
from fractions import Fraction as F
from math import factorial,prod
from sparse120 import exp_lo,log_pair
o=F(1)
def eupper(x):
    return exp_lo(x)+x**151/factorial(151)/(1-x/152)
def verify():
    lowS=F("1.60")
    lowR=F("2.99")
    cS=(1-1/eupper(lowS))/lowS+F("1.61")**9/(10*factorial(9))
    cR=2*(1-(1+lowR)/eupper(lowR))/lowR**2+2*F("2.996")**13/(15*factorial(13))
    assert cS*cR<F(".09")
    assert log_pair(F(5))[0]>lowS and log_pair(F(20))[0]>lowR
    assert eupper(F("4.606"))<101
    assert F(".00018")*8+F(".000012")*12<F(".00159")
    assert F(".5002")+F(".00159")<F(".502")
    assert F(".02")/F(".0000006")<33334 and 33335**20<2**320
    assert 101**3*2**(320+10400)<2**10742
    assert 10**10*2000*2**10742<2**11000
    assert 5500*F(".694")+9*F("2.303")<37*120
    assert F(".502")/F(".0000006")<900000 and 900001**20<2**400
    assert 10**8*(2*10**6)**3*2**5000*2<2**5300
    assert (2*10**6)**6<2**126 and 5300+400+126+200<7000
    assert (1+F(".98")+F(".00177"))/2<F(".991")
    assert F(".09")*2350<212
    assert F("1.001")*128*750*150<2*10**7
    assert 6*F(".09")*F(".2")*F("2.5e-9")<F("3e-10")
    print("C_S, C_R, combined",float(cS),float(cR),float(cS*cR))
    for theta,A,limit,Sfee,Cfee,fixed in [
        (F("1e-5"),3000,F("1e-19"),F(".00130"),F(".0007"),F("1e-9")),
        (F("1e-6"),450,F("8e-20"),F(".00020"),F(".0007"),F("4e-10")),
    ]:
        if A==450:
            assert F(".15")*F("2e-6")*450+7*F("3.6e-17")/F("4e-12")<Sfee
        r=F(".89")*(F(".00395")*theta-F("1e-10"))-(Sfee+Cfee)*theta-fixed
        assert r>0 and r*r>212**2*A*limit*theta
        print("theta",float(theta),"A",A,"fixed residual",float(fixed))
if __name__=="__main__":
    if not __debug__:raise RuntimeError("Run without -O")
    verify()
