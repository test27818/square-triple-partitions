"""Small rational interval checks for two_chances_audit.md."""
from fractions import Fraction as Q
from verify_two_sources import e_lower


def ln_series(y):
    # 1 <= y <= 2
    v = (y-1)/(y+1)
    s = 2*sum(v**k/k for k in range(1,42,2))
    tail = 2*v**43/(43*(1-v*v))
    return s, s+tail


log2 = ln_series(Q(2))


def log_bounds(y):
    y = Q(y)
    assert y >= 1
    n = 0
    while y > 2:
        n += 1
        y /= 2
    a, b = ln_series(y)
    return a+n*log2[0], b+n*log2[1]


def binary_cost(m, z):
    a,b = log_bounds(Q(m,z))
    c,d = log_bounds(Q(m,m-z))
    return (m*log2[0]-z*b-(m-z)*d,
            m*log2[1]-z*a-(m-z)*c)


def f_lower(w):
    p = e_lower(Q(93,10)*w)
    z = (p-1)/(3*p+1)
    return 2*sum(z**k/k for k in (1,3,5,7,9))


def score_check():
    ratio_hi = Q(693153, 10**6)
    assert log_bounds(Q(200001,100000))[1] < ratio_hi
    total = Q()
    for i in range(31):
        for j in (7*i,7*i+6):
            w = Q(287,1000)-(30+j*ratio_hi)/1000
            total += Q(7,2)*Q(f_lower(w)*10**10//1,10**10)
    for c, lower in [(591,5649),(580,5751)]:
        value = total-Q(93*c,1000)
        assert value > Q(lower,100)
        print("score",c, "lower floor, scale 10^6", value*10**6//1)
    assert f_lower(Q(107,1000)) > Q(37,100)
    assert binary_cost(217,31)[0] > Q(614,10)
    assert log_bounds(Q(2*(217-31),217))[0] > Q(53,100)
    assert e_lower(Q(38,10)) > Q(100,3)
    assert Q(30)+216*ratio_hi < 180
    assert Q(2,100)+Q(2,5)*ratio_hi < Q(36,100)
    assert (32+256*ratio_hi)/600 < Q(34908,10**5)
    assert 53*Q(11246,10**5)>Q(591,100)
    assert 52*Q(11246,10**5)>Q(580,100)
    assert log_bounds(111)[1] < Q(471,100)
    assert log_bounds(115)[1] < Q(475,100)
    assert log_bounds(91)[1] < Q(452,100)


def table_check():
    slope_lo,slope_hi = log_bounds(Q(200001,100000))
    rows = [(500,218,3005,9733),(600,270,6738,11251),
            (700,321,11087,12766),(750,347,13487,13523),
            (800,373,15984,14279),(900,425,21215,15791)]
    for t,m,twice,goal in rows:
        a,b = log_bounds(t*10**10)
        assert b+(m-1)*slope_hi < Q(36*t,100) < a+m*slope_lo
        lo,hi = binary_cost(m,69)
        assert 200*lo//1 == 200*hi//1 == twice
        h = Q(15*t,100)
        lo,hi = log_bounds(1+h)
        assert 100*(h+18+lo)//1 == 100*(h+18+hi)//1 == goal
    print("six table rows verified")


def budget_check():
    assert Q(434,1000)*log_bounds(Q(1694,1000))[1] < Q(23,100)
    assert Q(434,1000)*log2[1] < Q(31,100)
    assert log_bounds(8*10**10)[1]/2 + Q(39,10) < Q(33,1000)*500
    assert e_lower(10,60)>40*500
    assert e_lower(18,90)>Q(6*13*2*6*4*500*9*100,26)
    assert e_lower(10,60)>384
    assert e_lower(40,140)>6*3*6*4*500*(3**8+1)
    cf=10**6*2*2*8*30**2*(2000*96)**2*100*96*6
    cb=2*10**6*8*2*200*(2000*96)**2*100*96*6
    assert log_bounds(max(cf,cb))[1]<60
    assert 10**6+4*5000**2*2+10**4 < 10**12//(2*500)
    print("coefficient budgets verified")


if __name__ == "__main__":
    score_check()
    table_check()
    budget_check()

