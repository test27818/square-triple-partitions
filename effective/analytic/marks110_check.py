"""Rational checks for marks110.md. Uses no LP or numerical search."""
from fractions import Fraction as F
from budget120_check import lo,hi

def constants():
    t=110
    h=F('55.101')
    hmin=F('54.99')
    L=lo(t)
    H=hi(h)
    assert (1000*t+3)*F('1.8') < F('.045')*lo(F('.64')*t-h)
    assert (1000*t+3)*F('1.5') < F('.34')*lo(F('.62')*t-h)
    assert 180*hi(1)*hi(F('5.3')) <1000*t
    assert F('.4')*hi(1)*hi(F('6.7')) <1000
    assert 3**500*hi(60)<lo(F('6.1')*F('100.4')/5)**5
    assert 4*H**6 < L**3*lo(F('.1')*t)
    assert H**69 < L**35
    assert H**21 < L**11
    assert 24*70*4<lo(F('.3')*hmin)
    assert 3*hi(2+8/hmin)<26
    bw=26*(1+hmin)**2
    assert 10**24*17**21*bw<lo(F('2.325')*hmin)
    assert 2*bw**2*17**21<lo(F('1.525')*hmin)
    assert 2400*10**12*hi(60)*10**24*17**21*bw<lo(F('4.125')*hmin/2)**2
    assert 10**40*bw*10**12*3**500*hi(60)<lo(F('13.55')*hmin/8)**8
    assert 120*(2+F('1.25')*hmin)<F('.01')*lo(F('.25')*hmin)
    assert F('3.1')*(24/lo(F('.64')*F('100.4')-h)+150/lo(F('100.4')-h)) < F('.01')
    assert 4*hi(F('7.25')*h/4)**4<lo(F('4.1')*F('100.4')/4)**4
    assert 1+F('3.1')*4+11+F('3.1')+1 < 30
    assert 80+7*22-390==-156
    print('marks110: arithmetic parameters passed')

def heights():
    for hh,rr,fl in [('55',17,True),('55.1',18,False)]:
        m=lo(hh)-(1 if fl else 0)
        M=hi(hh)+(0 if fl else 1)
        u=F('8.2')*10**15
        q=1/(1250*F('.49'))
        rho=F(200,49)
        tiny=F(2,10**23)
        z=q/(1-10*q)*(F('.501')*q+tiny+2*u*1111/(3*m))+tiny
        top=F('1.02')*M/(2*u*rho)*z
        assert top<rr
        tail=1-z-(1111*2*u*rho/(3*m)+z)/F('.24')
        assert tail>F('.999')
        assert F('.99')*m/(2*u*rho)>9400*(1000+3*rr)+1084000
        print(hh,'r upper in 0.001 units',-(-top*1000//1),'mass lower',int(F('.99')*m/(2*u*rho)))

if __name__=='__main__':
    constants()
    heights()
