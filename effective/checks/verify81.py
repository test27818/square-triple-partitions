"""Rational budget for a power-7 narrow marked moment at t>=100."""
from pathlib import Path
from fractions import Fraction as F
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'analytic'))
from mode_check import em,ep

def check():
    t=100
    K=80
    mu=500
    U=25
    # Scale, relabelling, and physical edge.
    assert U**K<em(F('2.58')*t)
    assert 4**K<em(F('1.11')*t)
    assert F('1.111')+F('.49')<F('1.602')
    assert 1800*F('1.111')<2000
    assert 2000<em(F('.08')*t)
    assert 1799*(1+ep(-F('.64')*t)*1800)<1800
    assert F('1.604')/899<F('.00179')
    assert (4*F('1.604')+F('.001'))/899<F('.0072')
    assert 100*K+400*t < F('.0001')*899*em(F('.2')*t)
    assert F('.0375')-2*F('.00179')>F('.0336')
    assert 98*100 < F('.01')*em(F('.2')*98)
    assert F('.694')/F('.8')+F('.01') < 1
    assert F(3,4*98)<F('.008')
    assert F('.758')+F('.19')/4<F('.806')
    # Rules for the full, mixed, and empty retrieval sets.
    assert 80*2**K < em((F('.14')*mu-64)*t)
    assert F('.001')*mu > F('.36')+F('.04')
    assert U*(1+ep(F('.36')*t)) < em(F('.001')*mu*t)
    assert F('.229')*mu > F('2.58')+64+47+F('.05')
    assert F('.4')+F('.18')+10*(F('.017')-F('.1'))<0
    assert 1+2*59<=119 and 17*8*U<59**2
    assert F(119**2,1799)<F('2.81')**2
    # The kernel bound for comparisons includes both band-normalizations.
    assert 80+64+3*28+2*F('2.58')+F('1.11')-250 < -15
    assert F('2.58')+64+80+84-500<-260
    assert 3*10**22*10**54*16387*50**K*16<em(F('5.5')*t)
    assert 22-F('5.5')-F('.37')>16
    assert F('.40')*500>2*35+3*28+40
    assert 2*35+3*28+10+2*F('2.58')+F('1.11')+70 < 250
    assert F('3.2')*10**4*11<em(13)
    assert 10-2-F(13+K//2,t)>7
    print('OK: t>=100, 10<=K<=80, 22<=A0<=28, C-infinity<=35')
if __name__=='__main__':check()

