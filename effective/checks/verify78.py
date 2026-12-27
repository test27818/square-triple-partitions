"""Finite arithmetic for 78. Fractional exp bounds, no sampling."""
from fractions import Fraction as F
from math import comb, factorial
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'analytic'))
from mode_check import em,ep

t=F("120.4")
h0=F("57.25")
h=h0+F('.001')
m=287
BW=26*(1+h)**2
U2=180
def average():
    # E (1+omega)^{-2} 和三个自由坐标上的两个倒数同时平均。
    lam = F('.10498')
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
    assert ep(-lam)<F('.901') and p1<F('.926')
    assert ep(-3*lam)<F('.730') and p3<F('.835')
    assert F('.812')**2>F('.730')*F('.901')
    assert F('.914')**2>F('.835') and F('.823')**2>F('.730')*F('.926')
    assert F('.812')+F('.10502')*(F('.914')+F('.823'))<1
    mult=(F('.901')/F('.730'))**m
    assert mult<em(61)
    assert F('.730')**m*em(t)>10**11
    assert F('.901')**m*em(F('.28')*t)>1
    assert 8*(F(1,3)+4*ep(61-F('.575')*t))<3
    assert 3*40*4+2*20**2*14*160*16*F(1,10**11) < 25**2
    print('one-coordinate and three-coordinate masses (*10^8, upper)',
          (10**8*p1).__ceil__(),(10**8*p3).__ceil__())


def arcs():
    # delta=.1 for both long true primes. A=10^6 includes the major arc.
    assert 10**6*(10**6+600+30)<em(28)
    assert 28<em(4) and 3*28+4*4<t
    assert em(F('.25')*t)>10*(F('1.5')*t)**2*20000*t
    assert em(F('.30')*t)>10*(F('1.4')*t)**2*10**8*t
    assert 600*t<em(F('.38')*t)
    assert 2<em(F('.01')*t)
    assert 100*(10**6+600+30)*t+3<em(F('.2')*t)
    assert 2*ep(F('.58')*t)+1200*t < em(t)/40
    assert em(t)/10**8>10**6*(10**6+600+30)*t
    assert 620*3400<22*10**12*F('9.6e-8')
    assert 10*ep(F('.36')*t)<F('4e-9')*em(t)
    assert 2*ep(10*h)<em(11*t)
    assert F('1.02')/F('.495')<F('2.1')
    assert F('4.2')<em(F('.0125')*t)
    assert F('2.5')*10**4*11<em(13)
    assert F('1.601')<3*F('.693')
    assert 1 < F('.362')*4*F('.693')

def windows():
    assert (6*t+3)*F('1.111')+1 < em(F('.065')*t)/2
    assert 2*(F('2.72')*F('.84')/6)**720 < em(-5*t)
    assert F('.10502')*m < F('.28')*t
    assert F('.09')**m*F('.9')>ep(-7*t)
    assert F('1.10502')**m<em(29)
    assert F('2.10502')**m<em(2*t)
    assert 2**(2*m)<em(4*t)
    assert F("1.111")*(2*10**4*t+3)<em(F('.13')*t)
    assert 10**7*t+4*ep(F('.49')*t)<F(2,30)*em(t-h)
    assert em(t-h)/3-4*ep(F('.36')*t)>3*ep(F('.425')*t)
    # Real smoothing and Fourier cutoff
    assert 2+F("1.1")*10*h<210*F("3.14")
    assert U2*10**50<em(3*h0)
    E=F('5.4')-F('.14')-13/t+F('.9875')
    C=2*3*25*128*2*200*5*210**2
    selected=F('1.02')*F('.362')*C*U2*ep(h+(F('2.36')-E/2)*t)
    print('selected * H upper',selected.__ceil__())
    assert selected<150

def projections():
    assert 4*ep(F('5.6')*h)<em(F('2.7')*t)
    assert 24*100*U2*ep(29)*BW*10**24*17**21 < em((F('5.6')*F(15,16)-2)*h0)
    assert 2*BW**2*17**21 < em((F('5.6')*F(15,16)-F('3.7'))*h0)
    assert 10**40*BW*U2*F('2.10502')**m < em(10*h0)
    assert 21*h<11*t and 6*h<3*t and 69*h<34*t
    assert 10**5*U2 < em(F('.64')*t-h)
    # Freeze on the true window, one charge per block
    assert 2*300*21*4*30*ep(29)*5*200*70*U2 < em(t-h)
    # The integer cutoff j=2ceil(900t) includes two neighbouring sieve orders.
    assert 1800/(3*F('2.72'))>ep(F(9500,1800))
    assert (1800*t+3)*ep(F('.38')*t)+10**8*t < F(2,300)*em(t-h)
    assert 8*F("2.7")+3+11+19+5 < 70
    assert 80+7*120-1400 < -470
    assert F('2.7')+1400<1403 and 1403+F('2.7')<1406
    assert 2806+34+3+5+200<3500
    print('projection bounds OK')
if __name__=='__main__':
    average()
    arcs()
    windows()
    projections()

