"""Exact endpoints for short100.md and sieve100.md. No numerical search."""
from fractions import Fraction as F
from budget120_check import lo,hi

def low():
    t=100
    h=F('57.251')
    assert lo(F('.76')*t-h)>3*(F('.48')*t)**2*42*t
    assert lo(t-h)>60000*t*200*t
    assert lo(F('.28')*t)>10*(F('1.44')*t)**2*20000*t
    assert 4*hi(F('7.25')*h/4)**4 < lo(105)**4
    assert 10**12*hi(12*h/5)**5 < lo(110)**10
    assert 100*hi(h)<F('.00005')*lo(72)
    assert 200*(1+F('1.25')*h)*hi(h)<F('.006')*lo(72)
    assert 2*10**12*(1+F('1.25')*h)*hi(h)<F('.001')*lo(100)
    assert 3600*1201*49<F('3.1e-13')*lo(48)
    assert F('3.1e-26')*hi(h)<F('.23')
    assert 14*(F('1.5')+F('2.75'))+2100*hi(h)/lo(100)<100

def large():
    t=100
    h=F('57.251')
    assert 3**300*10**4 < lo(85)**4
    assert 3**300*hi(54) < lo(100)**4
    assert 1+F(4,1)/lo(36)<F(148,1)/(hi(5)-1)
    assert F('.70')*lo(64-h)/F('1.8')>F('331.8')
    assert (F('3.4')*t+202-5*F('331.8')+11*t)<-2
    assert F('1.8')*hi(h)<F('.003')*lo(64)
    assert 2*lo(62-h)>F('230.9')
    assert F('.40')*t+148-5*F('230.9')<-F('9.6')*t
    assert 500*10**3*hi(F('.82')*t)<lo(F('1.6')*t)
    assert 100*10**4<lo(14)
    assert F('.16')*hi(1)*hi(8)<2000
    assert (2000*t+3)*10**4*t*F('1.5')<F('.001')*lo(t-h)
    assert 6*hi(h)<F('.008')*lo(64)
    assert 4*hi(F('1.5')*h)**4 < lo(F('87.5'))**4
    assert 69*h<40*t
    assert 10**30*10**8*hi(54)<lo(100)**2
    assert 10**30*10001<lo(100)
    assert 2400*10**8*hi(54)<lo(F('1.45')*F('57.25'))
    assert 10**40*26*(1+h)**2*3**300*hi(54)*10**8<lo(F('57.25'))**10
    assert F('3.1')*(24/lo(64-h)+150/lo(100-h)) < F('.099')
    assert hi(108)*10**4 < lo(100)**2
    assert 4-146*6+127==-745
    assert F(480-34,2)-150==73
    assert F(140+7*120-1400,2)==-210

if __name__=='__main__':
    low()
    large()
    print('t = 100, h in [57.25,57.251] arithmetic endpoints passed')

