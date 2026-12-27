"""Rational, no search. Bounds for marks100 sections 1--4 and major110."""
from fractions import Fraction as F
from budget120_check import lo,hi
from marks110_check import constants,heights

def product_cutoff():
    t=F('100.4')
    h=F('55.101')
    assert F(4,9)*lo(F('.66')*t-h)>31300
    assert F(8,15)*lo(F('.62')*t-h)>677
    assert (hi(6)-1)*(1+F(4,1)/lo(F('.34')*t))<403
    assert 6*31300-926-40>1800*t
    assert 5*677-F('.4')*t-148 >31*t
    assert 30000*hi(F('.41')*t) < lo(t)
    assert (2000*t+3)*10000*t*F('1.5') < F('.001')*lo(t-h)
    assert 10**6*t < F('.001')*lo(t-h)*F(2,3)
    assert 10**30*10**12*hi(60)<lo(t)**2
    assert lo(F('10.83')) > 500*t
    assert (F('10.83')+291*F('.080')) < F('.34')*t
    assert hi(F('.080'))<F('1.2')
    assert 292*(F('.080')+F(10,1)/lo('10.83')) <24

def powers():
    t=F('100.4')
    h=F('55.101')
    H=hi(h)
    assert 4*H**6<lo(F('3.4')*t/4)**4
    assert H**21<lo(F('11.6')*t/12)**12
    assert H**69<lo(t)**38
    assert H**6<lo(F('3.3')*t/4)**4
    assert 10**9*10**21*(4*H**6)**2*t*(1+4*t)*2<lo(t)**14
    assert 10**8*H**21*(4*H**6)**3*10**24<lo(t)**24
    assert 1750-4*234-460-100>200
    assert 390-80-7*22==156
    assert 78-38-4-7>28
    assert 1500-788-38-4>600
    assert F('27.2')+F('3.3')+F('11.6')+1+14+5<80

def arcs():
    assert F('.249')**3 > F('.00011')*134*F('1.01')**2
    assert F(6010,10**8)+10/lo(64) < F('.000061')
    assert 19*28+22==554
    assert 554+136-3*280==-150
    assert 2*(3*28+23)==214
    assert -2000+136+280==-1584
    assert 554+280+214-1584<-500
    assert F('.40')*hi(1)*hi(9)<20000
    assert (20000*100+3)*hi(38)+56*100<lo(100)/20
    assert lo(30)>10*(F('1.4')*100)**2*20000*100
    assert lo(100)>10**7*10**5*100
    assert 8*11*hi(0)<lo(100)
    assert F(".01")*lo(100)>280*100+10
    print('A0=22..28, high major and t=100.4 recovery thresholds passed')

if __name__=="__main__":
    constants()
    heights()
    product_cutoff()
    powers()
    arcs()
