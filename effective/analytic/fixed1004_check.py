"""Exact local budget, for 100.4 and 55.1. No marker search."""
from fractions import Fraction as F
from budget120_check import lo, hi
from marks100_check import product_cutoff,powers,arcs
from marks110_check import constants

t=F('100.4')
h=F('55.101')
a=F('55.1')
H=hi(h)
A=lo(a)
def local():
    bw=26*(1+h)**2
    assert bw*10**24*17**21 < lo(F('2.325')*a)
    assert 2*bw**2*17**21 < lo(F('1.525')*a)
    assert 4*hi(F('7.25')*h/4)**4 < lo(F('4.1')*t/4)**4
    assert (1+F('1.25')*h)*(200/lo(F('.72')*t-h)+2*10**12/lo(t-h)) < F('.01')
    assert 120*(2+F('1.25')*h)<F('.01')*lo(F('.25')*a)
    assert 10**12/lo(t-h)+1/A**2 < F('1e-6')
    assert F('3.1e-26')*H < 1

def powers100():
    # 292 bands. Here h is an upper rounding of log ceil exp(55.1).
    assert 4000**2<10**12
    assert 292*(F('.08')+10/lo('10.83'))<24
    assert 4*hi(F('1.5')*h)**4<lo(F('3.4')*t/4)**4
    assert H**6<lo(F('3.3')*t/4)**4
    assert H**69<lo(t)**38
    assert H**21<lo(F('11.6')*t/12)**12<lo(t)**12
    assert 460<500 and 390+4+4<500
    assert 80+7*22-390==-156
    assert F(215-31,2)==92
    assert 4*234+460+100<1750-200
    assert 788+38+4+120<1500
    assert F('3.1')*(24/lo(F('.64')*t-h)+150/lo(t-h))<F('.01')

def glue():
    u0=F('8.2')*10**15
    u1=u0*F(200,49)
    low0=lo('55.1')/(2*u0)
    low1=lo('55.1')/(2*u1)
    high1=(hi('55.1')+1)/(2*u1)
    q=F(1,1)/(1250*F('.49'))
    for cost in (1000,1160):
        z=q/(1-10*q)*((cost+111)/(3*low0)+F('.501')*q+F(2,10**23))+F(2,10**23)
        r=F('1.02')*high1*z
        norm=1-z-((cost+111)/(3*low1)+z)/F('.24')
        result=9400*(cost+3*18)+1084000
        assert r<18 and norm>F('.999')
        assert result < 12577183 < F('.99')*low1
        print('A',cost,'r upper in 1e-6',-(-r*10**6//1),'m lower',int(F('.99')*low1),'m upper',result)

if __name__=='__main__':
    constants()
    product_cutoff()
    powers()
    arcs()
    local()
    powers100()
    glue()

