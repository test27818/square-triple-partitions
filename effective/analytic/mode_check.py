"""有限有理核算。只使用标准库，不调用浮点初等函数。"""
from fractions import Fraction as F
from math import factorial, comb

S = 10**22


def down(z):
    return F((z * S).__floor__(), S)


def up(z):
    return -down(-z)


def exp_bounds(z):
    z = F(z)
    if z < 0:
        lo, hi = exp_bounds(-z)
        return 1 / hi, 1 / lo
    k = 0
    while z > 2:
        z /= 2
        k += 1
    term = total = F(1)
    for j in range(1, 23):
        term *= z / j
        total += term
    # 余项从 23 阶起，相邻比值不超过 2/24。
    lo, hi = down(total), up(total + 2*term*z/23)
    for _ in range(k):
        lo, hi = down(lo**2), up(hi**2)
    return lo, hi


def em(z):
    return exp_bounds(z)[0]


def ep(z):
    return exp_bounds(z)[1]


def log_lower(x):
    # 1<=x<=4，在 atanh 系列保留 18 项，每项向下取整。
    assert 1 <= x <= 4
    z = down((x - 1) / (x + 1))
    term, zz, total = z, down(z*z), F(0)
    for j in range(18):
        total += down(term / (2*j+1))
        term = down(term * zz)
    return 2*total


def core():
    for d, a, b, alpha, beta in [(1,501,603,708,540), (2,251,373,501,848)]:
        lam = F(6931*d,10000)
        v = sum((-lam)**j * sum(F(1,k) for k in range(1,j+2))
                / factorial(j+1) for j in range(17))
        assert ep(-lam) < F(a,1000) and v < F(b,1000)
        assert a*1000 <= alpha**2
        assert (d*694)**2 * b <= 1000 * beta**2
        assert a * em(F(694 if d == 1 else 1384,1000)) > 1000
    assert 16*17**2*8**2*12*40*2 < 10**10
    assert 2*17**2*11*10*2*4 + 2*17**2*12*10*16 < 10**8
    assert 110*(1+14) < 2000 and em(14) > 10**6
    assert 2*500*(2000+4*(30*100+6*2000**2)) < 10**12


def joint():
    t, h, r = 410, F('95.01'), 188
    assert ep(F('.69315')) < F('2.00001') < em(F('.69316'))
    am = [F('.043') + j*F('.69315')/t for j in range(r)]
    ap = [F('.043') + j*F('.69316')/t for j in range(r)]
    low, high = ([F('.28')-a/2 for a in aa] for aa in (ap, am))
    assert ap[-1] < F('.36') and em(am[0]*t) > 10**5*t
    assert low[-1] > F('.1004') and high[0] < F('.259')
    assert em((F('.04')*t - F('3.90')) * 2) > 16*10**7*t
    assert em(F('.058')*t) > 4*10**7*t
    assert em(F('.061')*t) > 16*10**7*t
    assert (34*ep(F('-.03')*t)) * em(F('.021')*t) < 1
    assert 10**12 < F('.013')*em(F('.078')*t)
    assert 10**4 < em(F('.023')*t) and 10**12 < em(F('.068')*t)
    assert 101*ep(1)*ep(F('1006.01')/180) < 180*t
    assert F('.1095')*32-F('1.215')-F('.023')-F('1.39')*32/t > 2
    assert em(F('.025')*t) > 40*t and em(F('.07')*t) > 12*10**8*t
    assert em(F('.035')*t) > 4*(t*t+2)
    assert em(F('.01')*t)**2 > 384
    assert em(F('.02')*t) > 289
    assert F(160*r, 10**5*t) < F('.0008') and ep(F('.0008')) < F('1.001')
    assert sum(comb(r,j) for j in range(33))*ep(F('46.87')) < 2**r
    data = [
        # b, c, tilt, D, eta, anti-concentration, failure, gamma, outer, cost, modes
        (1,'5.34','9','45.92',65,'.23','46.38','-.49','2.36','54.78','21.56'),
        (1,'5.20','9.2','47.20',63,'.23','46.70','.53','1.265','58.57','21.15'),
        (3,'8.79','11.5','93.68',108,'.155','95.52','0','3.54','65.37','29.11')
    ]
    J = 2000*(1+h)
    costs = [2*8*10**4*2*900*100*(1+h)*6*J**2,
             2*8*2*10**6*2*200*100*(1+h)*6*J**2,
             2*8*3*10**5*40*4*5*900*J**3]
    for index, row in enumerate(data):
        b, c, s, D, eta, anti, failure, gamma, outer, cost, modes = map(F,row)
        assert b < em(s*low[-1])
        d0, e0 = -s*c, F(0)
        for wl, wu in zip(low, high):
            d0 += log_lower((1+b)/(1+b*ep(-s*wl)))
            e0 += down(2*b/(b+ep(s*wu)))
        assert d0 > D and e0 > eta
        assert anti**2 * eta * (1-ep(-s*F('.1004')))**2 > 1
        prev = ep(F('-46.87')) if b == 1 else 0
        assert F('1.0012')*(prev+anti*ep(-D)) < em(-failure)
        if b == 1:
            a, v, theta = map(F, ('.708','.540','3.6'))
        else:
            a, v, theta = map(F, ('.501','.848','3.1'))
            assert c > 32*high[0]
        loss = sum(a+v*up(ep(-theta*w))-1 for w in low)
        assert loss < 0
        assert ep(theta*(c+F('.60'))) + (v/(1-a))**32 < em(modes)
        E = c - F('.75') - 2*gamma
        assert costs[index] < em(cost)
        budget = (E/2-outer)*t-cost-modes-h
        assert budget > F('1.5')
        # 输出只取向下截断的小数。
        print('pyd'[index], 'D', int(d0*10**5), 'eta', int(e0*10**5),
              'mode saving', int(-loss*10**5), 'margin', int(budget*10**5))
    assert 3*F('1.01')*ep(F('1.5')) < 16
    assert 10 < F('.009')*em(F('7.1'))
    assert 6*(1+F('7.83'))*(1+F('.694')) < 90
    assert em(F('7.83')) > 2500 and em(F('.694')) > 2
    assert F('.362')*F('.6931') > F('.25')
    first = F('1.02')*F('4.1')*16*F('3.5')*F('8.1')*F('.251')
    second = F('1.02')*F('4.1')*4*9*F('1.01')*90*F('.362')
    assert first*ep(h-F('46.38')-F('46.70')) < 3300
    assert second*ep(h-F('95.52')) < 3000
    k = F('1.38')
    assert 4 < em(k*t-F('5.93')*h)
    assert 4 < em(2*t-F('6.93')*h)
    assert 10**5*k**2*t**3 < em((1-k/2)*t-h)
    assert 3*(h+24)+4*5 < t and h+24 < em(5)
    assert (10**5)**2 * (F('11.2')*t)**9 < em(F('.244')*t)
    B = 25*(1+h)**2
    assert B*10**24*17**21 < em((F('5.93')*15/16-F('4.22'))*95)
    assert 2*B**2*17**21 < em((F('5.93')*15/16-F('4.66'))*95)
    assert 10**12*ep(4*h-t) + 24*70*ep(-F('.22')*95) < F('.10')
    assert 21*h < 6*t and 6*h < 2*t and 300*h < 86*t
    assert 3*F('5.93')*h < 5*t
    assert 10**30*B < em(t-F('2.8')*h)
    assert 10**6 < em((F('4.66')/2-F('.18')-F('1.4'))*95)
    assert 10**125*10**5*(1+h) < em(F('3.5')*95)
    assert 10 < em(11*t-34*h)


if __name__ == '__main__':
    core()
    joint()
    print('OK. Displayed integers are lower bounds multiplied by 100000.')

