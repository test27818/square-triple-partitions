"""Rational scale checks for line_81.md. Only the Python standard library."""
from fractions import Fraction as F
from math import factorial, gcd

t = F("100.4")
K = 80


def series(x):
    assert 1 <= x <= 2
    w = (x-1)/(x+1)
    # Error at most 2*(1/3)^49/(49*(1-1/9)) < 10^-22.
    return sum(2*w**j/j for j in range(1,49,2))


LOG2 = series(F(2))


def logbounds(n):
    x = F(n)
    assert x > 0
    power = x.numerator.bit_length()-x.denominator.bit_length()
    y = x/F(2)**power
    if y < 1:
        power -= 1
        y *= 2
    main = series(y)+power*LOG2
    radius = F(abs(power)+1,10**22)
    return main-radius, main+radius


def upper(n):
    return logbounds(n)[1]


def exp_small(f):
    x = F(f)
    assert 0 <= x <= F(".2")
    return sum(x**j/factorial(j) for j in range(20)) + 2*x**20/factorial(20)


def congruence_check():
    count = 0
    cases = [(1,1),(1,6),(1,10),(2,3),(3,2),(5,6),(6,5),(10,1)]
    for A,B in cases:
        for u in range(2,21):
            for v in range(2,21):
                if gcd(u,v) != 1:
                    continue
                c = (-pow(v,-1,u)) % u
                d = (1+v*c)//u
                assert 0 <= c < u and 0 < d < v
                for lam in range(B):
                    wanted = u % A == 0 and (c-lam*u) % B == 0
                    first = (u%A == 0 and gcd(u,B) == 1 and
                             (c-lam*u)%B == 0 and (v*c+1)%u == 0)
                    second = (u%A == 0 and gcd(v,A) == 1 and
                              (u*(d-lam*v)-1)%(v*B) == 0)
                    assert first == second == wanted
                    count += 1
    print("Checked inverse congruences:",count)


def root():
    assert t - upper(4) > 99 and F(3,4*99) < F(".0076")
    assert upper(2)/F(".8") + F(".01") < 1
    assert upper(99*101*100) < F(".2")*99
    assert upper(15*10**4) < F("49.5")
    assert upper(24)+2*99 < F(".0001")*10**40 and 40*upper(10) < 99
    assert F(".7576")+F(".0002") < F(".759")
    assert 2*F("1.601")/37 <= F(".08655")
    assert 2*F("1.601")/F("10.1") <= F(".319")
    assert 2*F("1.595")/10 <= F(".319")
    assert F(".1205") - F(".08656")*F(".3795") > F(".0876")
    assert F(".66") - F(".341")*F(".759") > F(".4")
    assert upper(10**8*t) < F(".23")*t
    assert F(".04")*t > upper(19)
    assert 2/F(6)+F(".000001") < F(".333335")
    assert F(".333335")*K/10**8 < F("2.67e-7")
    assert F(".333335")*400/10**8 < F("1.34e-6")
    assert F("1.601")*F(".000001")+F(".333335")*(F(K,2)+F("1.601"))/(10**8*t) < F(".00001")
    assert upper(F(19)*F("1.601")*1000) < F(".28")*t
    assert upper(20*10**10*133)<t
    assert 31+2*upper(25)+67*t < 80*t
    assert F(".08656") + F(".0003") + 80*F("2.67e-7") - F(".0875") < -F(".00046")
    assert F(".31901") + F(".0003") + 80*F("2.67e-7") - F(".3198") < -F(".00046")
    assert -F(".0001") + (90+100/t)*F("2.67e-7") < -F(".000075")
    print("Rectangle, table and grid constants passed")


def operators():
    assert 2*upper(2)+F(".001") < F("1.39")
    assert F(".77")*K == F("61.6")
    assert K*upper(25)/t < F("2.57") and K*upper(4)/t < F("1.11")
    assert (upper(80)+K*upper(2))/t+F("61.6") < F(".14")*500
    assert upper(50)/t+F(".36") < F(".001")*500
    assert upper(34)/t+F("2.57")+F("61.6")-F(".229")*500 < -50
    assert (-50+F(".77"))/2 + F("1.11") < -23
    cmp_bound = (K*100+upper(2))/t + F("5.14")+F("61.6")+66+F("1.11")-250
    assert cmp_bound < -36
    assert (K*100+upper(25*K))/t + F("5.14")+F(".77")+66-500 < -300
    assert upper(3*10**22*10**54*16387*50**K*16) < F("5.5")*t
    assert upper(F("1.602")) < F(".01")*t
    assert F("5.5")+F(".37")-22 < -16
    assert upper(2*10**5)/t + 130-200 < -69
    assert (70*upper(2)+2*K*upper(25))/t + 140-250 < -104
    print("One-step bounds, including mixed rows and auxiliary terms, passed")


def score():
    assert upper(38*F("1.111")/F(".04")) < F(".07")*t
    assert F(".14")-F(".035") == F(".105")
    assert upper(1/F(".082")) < F(".025")*t
    assert 4*F("2.78") < F("3.335")**2
    assert F(6)/F("5.999") < F("1.0001")**2
    assert F("5.999") > F("2.449")**2
    assert F("1.0001")*(F("3.335")+F(".082")/F("2.449")) < F("3.4")
    assert F("1.0001")*(F("3.335")+1/F("2.449")) < F("3.8")
    assert 14-2-(40+upper(440000/F(".48")))/t > 11
    cases = [
        ("37","1.111",".04",".28048","12.67"),
        ("10.1","1.111",".04",".28694","13.32"),
        ("10","1.105",".04",".28702","13.32"),
        ("37",exp_small(".105"),".1048",".28528","12.19"),
        ("10",exp_small(".065"),".0648",".28960","13.08"),
    ]
    assert exp_small(".105") < F("1.111") and exp_small(".065") < F("1.105")
    assert 10/(500*t) < F(".0002")
    for d,r,v,w,c in cases:
        d,r,v,w,c = map(F,(d,r,v,w,c))
        assert F(".32")-(upper(d*r/v)+1)/(2*t)>w
        assert upper(F(385000**2)/(d*v))/2 < c
        print("D0 =",d,"w0 >=",w,"C <=",c)


if __name__ == "__main__":
    congruence_check()
    root()
    operators()
    score()
    print("All finite checks passed.")

