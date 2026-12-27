"""Finite arithmetic for 83. Fractional exp bounds, no sampling."""
from fractions import Fraction as F
from math import comb, factorial
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'analytic'))
from mode_check import em,ep

t=F("100.4")
h0=F("55.1")
h=h0+F('.001')
m=292
BW=26*(1+h)**2
U2=210000
def average():
    # E (1+omega)^{-2} 和三个自由坐标上的两个倒数同时平均。
    lam = F('.0798')
    p1=sum((-lam)**j*sum(F(1,k) for k in range(1,j+2))/factorial(j+1)
           for j in range(17))
    p3=F(0)
    # (3-a-b-ab)^j 按 (3-a)-(1+a)b 展开，分别积分。
    for j in range(17):
        I=F(0)
        for k in range(j+1):
            M=sum(F(comb(j-k,u)*3**(j-k-u)*(-1)**u*comb(k,v),u+v+1)
                  for u in range(j-k+1) for v in range(k+1))
            I += F(comb(j,k)*(-1)**k,k+1)*M
        p3+=(-lam)**j*I/factorial(j)
    assert ep(-lam)<F('.924') and p1<F('.943')
    assert ep(-3*lam)<F('.788') and p3<F('.873')
    assert F('.854')**2>F('.788')*F('.924')
    assert F('.935')**2>F('.873') and F('.863')**2>F('.788')*F('.943')
    assert F('.854')+F('.0802')*(F('.935')+F('.863'))<1
    assert (F('.924')/F('.788'))**m<em(47)
    assert F('.788')**m*em(t)>10**11
    assert F('.924')**m*em(F('.24')*t)>1
    assert 8*(F(1,3)+4*ep(47-F('.580')*t))<3
    assert 3*40*4+2*20**2*14*160*16*F(1,10**11)<25**2
    print('one and three masses (*10^8, upper)',(10**8*p1).__ceil__(),(10**8*p3).__ceil__())

def windows():
    assert (6*t+3)*F('1.084')+1 < em(F('.08')*t)/2
    assert (F('2.72')*F('.84')/6)**6<em(-F('5.1'))
    assert F('.0802')*m < F('.24')*t
    assert em(t-h)/3-4*ep(F('.34')*t)>3*ep(F('.420')*t)
    assert F('1.0802')**292<em(24)
    assert (2+F("1.1")*12*h)<250*F("3.14")
    assert 2*ep(12*h)<em(7*t)
    assert U2*10**50<em(4*h0)
    assert F("4.2") < em(F(".015")*t)
    assert F('.495')*F('2.1')>F('1.02')
    R=ep(F('.08'))
    assert 2*(R+F('.49')) < F('.08655')*37
    assert 37*R/F('.0798') < em(2*((F('.33')-F('.2904'))*t-F('.50')))
    assert 385000**2<37*F('.0798')*em(26)
    assert F('5.85')-F('.16')-13/t+F('.985')>F('6.52')
    assert 1<F('.362')*4*F('.693')
    cost=F('1.02')*F('.362')*2*3*25*128*2*200*5*250**2*U2
    upper=cost*ep(h+(F('2.34')-F('6.52')/2)*t)
    print('weighted substitution * H, upper',upper.__ceil__())
    assert upper<20

def arcs():
    A=10000
    D=10**6*(A+22+30)
    assert D<em(24) and 24<em(4) and 3*24+16<t
    assert F('.1')*em(F('.375')*t)>10**6*t*(F('1.25')*t)**2
    assert 2<em(F('.01')*t)
    assert 100*(A+22+30)*t+3<em(F('.20')*t)
    assert 2*ep(F('.58')*t)+44*t < em(t)/40
    assert em(t)/10**8>10**6*(A+22+30)*t
    assert 10**4+250*t<F('.02')*em(t)
    assert 20*ep(F('.36')*t)+F(1700,2*10**10)*ep(t)<em(t)/10**7
    # Taylor upper and lower absolute bounds for exp(t) are used independently.
    A0=22
    C=32
    B1=250
    D1=800
    loss=10*A0+20+9*A0+2
    assert loss==440
    assert loss+4*C+10-3*B1<-160
    assert max(-2*D1+4*C+8+B1,-1600+2*C+3)+2*(3*A0+24)+loss+B1+2<-300
    print("major arc constants OK")

if __name__=='__main__':
    average()
    windows()
    arcs()

