"""Rational check for 75, using the two elementary Taylor bounds from mode_check."""
from fractions import Fraction as F
from math import prod
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'analytic'))
from mode_check import em,ep

def main():
    t=F('140.4')
    V=F('.00270')
    one=F(1)
    assert 2*V/60*ep(F("8.5")) < 1
    assert em(F("3.01"))>20 and em(F(".70"))>2
    assert sum(one/(2*j)**2 for j in range(1,5))+one/16 < F(".5")
    assert sum(one/(2*j)**3 for j in range(1,5))+one/256 < F(".16")
    p0=prod((t-8)/(F('1.2')*t-j) for j in range(40))
    p1=F('3.01')**2/(F('.19')*t*(F('.19')*t-1))
    p2=F('.70')/(F('.15')*t)
    p3=F('.57')/(F('.055')*t*(F('.055')*t-1))
    assert F('1.2')*8<F('19.5')
    loss=F('1.002')*(p0+p1+p2+p3+F('1e-6'))
    assert loss<F('.068')
    row=prod(F(a) for a in '.96 .157 .920 .499 .735 .494 .177 .998 .928'.split())
    assert row>F('.0041')
    # Relative Euler product above Y, excluding the prime 2
    assert 1+1/(20*V)<20
    assert F("1.001")*(3*F("3.01")+5*F(".70")+(1/V-F(".99"))/20)<F("31.1")
    assert F(20)*(F(2)*F('1.5')*40/V+10) < 10**6
    assert 10**6*ep(-F('.45')*t)+10*ep(-t)<em(-F('.28')*t)
    assert F('.901')**356>ep(-F('.28')*t)
    # Bound both constants and the t-linear part.
    rates=[(F(".694"),2),(F(".406"),F(3,2)),(F(".288"),F(4,3)),(F(".183"),F(6,5))]
    for y,x in rates:assert em(y)>x
    k=sum(y*v for (y,x),v in zip(rates,map(F,["1.2",".055",".19",".15"])))
    assert 91*120*4 < em((F("1.38")-k)*t-F('31.1')-20)
    assert F(".95")**2>F(".901") and F(".103")**2>F(".10502")**2*F(".93")
    assert F('1.053')**356 < em(F('.132')*t)
    assert 320*6*4*t < em(F('.1')*t)
    E=F('7.22')-F('.14')-13/t-2
    exponent=4+F('.18')+F('.132')+F('.69')-F('2.9')-E/2
    C2=(30*100*25*22*100)**2*2*F('.615')*3000/F('4e-12')
    assert C2*10**16<em(-2*exponent*t)
    print('loss, units 1e-6',(loss*10**6).__ceil__())
    print('row, units 1e-8',(row*10**8).__floor__())
    print('Schur slope',k,'moment power',E,'remainder squared < 1e-16')
if __name__=='__main__':
    main()

