"""Rational numerical checks for phase_moment and two_sources."""
from fractions import Fraction as Q


def e_lower(x, n=14):
    s = Q(1)
    for j in range(n,0,-1):
        s = 1+s*x/j
    return s


def log_2_lower():
    return 2*sum(Q(1,3)**j/j for j in range(1,21,2))


def score_term(u):
    p = e_lower(11*u)
    z = (3*p-3)/(5*p+3)
    return 2*sum(z**j/j for j in range(1,21,2))


def check():
    assert e_lower(Q(693153,10**6)) > Q(200001,100000)
    assert Q(30)+216*Q(693153,10**6) < 180
    assert log_2_lower() > Q(69314718,10**8)
    assert e_lower(Q(25105293,10**6),100)>8*10**10
    assert e_lower(Q(20),80)>9*10**5*500
    assert e_lower(Q(30),100)>10**10*500
    g = -11*Q(1056,100)
    for i in range(7):
        for j in (31*i,31*i+30):
            u = Q(287,1000)-(30+Q(693153,10**6)*j)/1000
            g += Q(31,2)*Q(10**10*score_term(u)//1,10**10)
    assert g > Q(10572,100)
    assert score_term(Q(107,1000)) > Q(73,100)
    assert e_lower(Q(14),80)>Q(6*4*30*100*480*3,87)
    assert e_lower(Q(380,434)) > Q(2388,1000)
    assert 10**26*40*4*5*30**2*8**2*10**12<10**48
    print("double-source score lower floor, scale 10^6:", 10**6*g//1)
    for k,b,gamma,target in [(80,36,0,100479),(80,36,-49,110279),
                              (49,19,100,110877),(49,20,100,106127)]:
        theta = Q(b,100)
        a = k*(Q(1,2)-theta)+(k*(k-1)*log_2_lower()/4-k*Q(25105293,2*10**6))/500
        e = a-Q(3,2)*(1-theta)+(Q(34,100) if b==36 else 0)-Q(9,100)-Q(39*k,5000)-Q(2*gamma,100)
        assert 10**4*e>target
        print("phase bound", k,b,gamma, "floor, scale 10^4:",10**4*e//1)


if __name__ == "__main__":
    check()

