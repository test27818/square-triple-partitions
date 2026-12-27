"""Explicit constants for the two narrow-band moment tables, 77."""
from fractions import Fraction as F
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'analytic'))
from mode_check import em,ep

def step(t,d,start,gate,K,minV,w0):
    t,d,start,minV,w0=map(F,(t,d,start,minV,w0))
    b=(start+(gate-1)*d)/t
    assert F('.25')<b<F('.36') and em(b*t)>3*10**11*t
    assert em(start)>4000*t and (d-minV)*em(start)>10
    assert (F('.32')-w0)*t>F('.51')
    assert 1800*ep(d)<2000
    assert 1800*ep(d)/minV < em(2*((F('.32')-w0)*t-F('.51')))
    assert em((F('.28')-F('.216'))*t)>2000
    assert 1/minV<16 and ep(d)+F('.49')<F('1.601')
    assert 17*8/minV<2100
    assert F('1.601')<F('1.602') and F('1.602')/899<F('.00179')
    assert (4*F('1.602')+F('.001'))/899<F('.0072')
    assert F('.0375')-2*F('.00179')>F('.0336')
    assert F('.0336')-F('.0072')-F('.024')>F('.002')
    assert F('.008')-F('.0072')>F('.0005')
    assert 100*K+400*t < em(b*t)*F('.0001')
    assert 1+2*46<=94 and F(94**2,1799)<F('2.25')**2
    assert F('2.5')*10**4*11<em(13)
    assert F('32')**K<em(F('2.3')*t)
    assert F('16')**K < em(F('1.9')*t)
    assert F(81,4000)<F('.021')
    assert F(3,8)+F('.18')+10*(F('.012')-F('.108'))<0
    assert F(1,1)/minV<em(2*F('.012')*t)
    assert F('.159')*4000-81-F('1.9')>550
    assert (F('.615')*4000-760)>1001
    assert 2**70*16**(2*K)*10**200 < em(233*t)
    assert ep(F('.36')*t)*4<em(F('.38')*t)
    assert F('1.602')<em(F('.01')*t)
    print('t, min b, weight base',t,b,w0)

if __name__=='__main__':
    assert F(3,4*118)<F('.0064')
    assert 118*120 < F('.01')*em(F('.2')*118)
    assert F('.694')/F('.8')+F('.01')<1
    assert F('.757')+F('.19')/4<F('.805')
    assert F('.805')<F('.85')
    step('120','.105','13.13',215,58,'.10498','.2745')
    step('120.4','.065','13.09',280,78,'.06497','.273')

