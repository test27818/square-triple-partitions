"""单大素转移版 160 的有限核算。只用有理上下界和整数加法递推。"""
from fractions import Fraction as F
from math import comb, factorial
from mode_check import em, ep

t, h, r = 160, F('63.001'), F(10,9)
dm, dp = F('.10536051'), F('.10536052')
m, gate, gap = 420, 214, 30
assert ep(dm) < r < em(dp)
assert em(F('13.37')) > 4000*t
assert F('13.37')+(m-1)*dp < F('.36')*t
assert em(F('13.37')+(gate-1)*dm) > 22*10**12*t
assert dm - F(10,4000*t) > F('.10534')
assert dp + F(10,4000*t) < F('.10538')
assert r**2/((r-1)*r**gap) < F('.4711')
assert r+F('.4711') < F('1.583')
assert F('1.584')/899 < F('.00177')
assert (4*F('1.584')+F('.001'))/899 < F('.0071')
assert F('.0071')+F('.024') < F('.0336')-F('.0001')
assert F(3,4*158) < F('.005')
assert 74**2 < F('1.75')**2*1799
assert 2*10**4*11 < em(13)
assert F(2000)/F('.10534') < em(2*(F('.034')*t-F('.51')))
assert F('4.2') < em(F('.01')*t)
assert 620*3400 < F('9.6e-8')*22*10**12
assert F('1.583')/F('.693') < F('2.3')
assert 3*(10**8)*t < em(F('.17')*t)
assert ep(h) < em(F('.40')*t)
assert 4 < em(F('2.1')*t-F('5.25')*h)
assert 21*h < 9*t and 6*h < F('2.4')*t
assert 1+800*t < em(F('.09')*t-1-F(4,800*t))
assert 2*(2*10**4*t+2) < em(F('.11')*t)
assert F('2.01')*(6*t+2) < em(F('.05')*t)
assert (F('2.72')*F('.84')/6)**(6*t) < em(-5*t)
assert 6*t < 1000
assert 10**8*t+10*ep(F('.524')*t) < F(2,30000)*em(t-h)
assert 10**8*t*t < F('1e-5')*em(F('.60')*t)

def average():
    # E (1+omega)^{-2} 和三个自由坐标上的两个倒数同时平均。
    lam = F('.10534')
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
    assert F('.812')+F('.10538')*(F('.914')+F('.823'))<1
    mult=(F('.901')/F('.730'))**m
    assert mult<em(89)
    assert F('.730')**m*em(t)>10**11
    assert F('.901')**m*em(F('.28')*t)>1
    assert 8*(F(1,3)+4*ep(89-F('.59')*t))<3
    assert 3*40*4+2*20**2*14*160*16*F(1,10**11) < 25**2
    print('one-coordinate and three-coordinate masses (*10^8, upper)',
          (10**8*p1).__ceil__(),(10**8*p3).__ceil__())

def tail(unit=600):
    weights=[(unit*(F('.286')-(F('13.37')+i*dp)/(2*t))).__floor__()
             for i in range(m)]
    goal=5*unit
    a=[1]+[0]*(goal-1)
    fail=81**(m-gate+1)*100**(gate-gap)
    for j in range(1,m+1):
        if j>gap:
            w=weights[j-gap-1]
            for k in range(goal-1,w-1,-1):
                a[k]=81*a[k]+19*a[k-w]
            for k in range(w):
                a[k]*=81
        if j>=gate:
            fail+=19*81**(m-j)*sum(a[:goal-weights[j-1]])
    prob=F(fail,100**(m-gap+1))
    assert 200*r/(r-1)/(4000*t)<F('.004')
    assert ep(F('.004'))<F('1.005')
    print('ideal fail (*10^15, upper)',(10**15*prob).__ceil__())
    assert prob*F('1.005')<F('3.1e-11')
    miss=F('2.01')*F('1.6')*h*F('1.5')*F('3.1e-11')*ep(h)/F(682*10**13)
    print('missing weight times H, upper',miss.__ceil__())
    assert miss<3200

def expenses():
    assert (2+F('1.1')*8*h)<180*F('3.14')
    assert F('1.10538')**m < 10**19
    assert 3**m+F('2.10538')**m < em(3*t)
    assert F('.09')**m > ep(-7*t)
    assert 10**5<em(F('.64')*t-F('1.4')*h)
    assert 24*100*10**19 < em(F('.90')*63)
    assert 10**40*26*(1+h)**2*(3**m+F('2.10538')**m)<em(11*63)
    E=5-F('.14')-F(13,t)+F('.99')
    const=2*3*25*128*2*200*5*180**2
    selected=const*ep(h+(F('2.36')-E/2)*t)
    print('selected weight per block times H, upper',selected.__ceil__())
    assert selected<1100
    assert F('1.02')*F('.362')*1100<410
    assert 10**50<em(2*63)
    # 在真实支撑上先付冻结幂，不用整个放宽框的旧常数。
    assert 2*300*21*4*30*10**19*5*200*70 < 10**32 < em(t-h)
    print('finite inequalities OK')

if __name__=='__main__':
    average()
    tail()
    expenses()

